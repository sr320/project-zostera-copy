"""Offline tests for `zostera environment` (src/zostera/environment.py)."""
from __future__ import annotations

import csv
from pathlib import Path

import pytest
from click.testing import CliRunner

from zostera import environment
from zostera.cli import main

REPO_ROOT = Path(__file__).resolve().parents[1]


def test_haversine_km():
    assert environment.haversine_km(38.32, -123.05, 38.32, -123.05) == pytest.approx(0.0)
    # 1 degree latitude ~ 111.195 km
    assert environment.haversine_km(38.0, -123.0, 39.0, -123.0) == pytest.approx(111.195, abs=0.2)


def test_griddap_url_clamps_bounds():
    u = environment.griddap_url("thetao_baseline_2000_2019_depthsurf", ["thetao_mean"], 89.95, 179.95, 0.2)
    assert "thetao_mean[(2010-01-01T00:00:00Z)][(89.7500):(89.9750)][(179.7500):(179.9750)]" in u


def test_parse_griddap_csv_skips_units_and_nans():
    text = (
        "time,latitude,longitude,thetao_mean,thetao_max\n"
        "UTC,degrees_north,degrees_east,degree_C,degree_C\n"
        "2010-01-01T00:00:00Z,38.1,-123.1,NaN,16.0\n"
        "2010-01-01T00:00:00Z,38.2,-123.2,12.5,17.0\n"
    )
    cells = environment.parse_griddap_csv(text, ["thetao_mean", "thetao_max"])
    assert len(cells) == 1
    assert cells[0] == (38.2, -123.2, {"thetao_mean": 12.5, "thetao_max": 17.0})


def test_query_point_layer_expands_radius_when_land_masked():
    calls = []

    def fake_get(url: str) -> str:
        calls.append(url)
        if len(calls) == 1:
            return (
                "time,latitude,longitude,so_mean\n"
                "UTC,degrees_north,degrees_east,PSU\n"
                "2010-01-01T00:00:00Z,38.3,-123.0,NaN\n"
            )
        return (
            "time,latitude,longitude,so_mean\n"
            "UTC,degrees_north,degrees_east,PSU\n"
            "2010-01-01T00:00:00Z,38.3,-123.5,33.12345\n"
            "2010-01-01T00:00:00Z,38.3,-123.2,33.5\n"
        )

    vals, snap_km = environment.query_point_layer(
        38.3, -123.0, "so_baseline_2000_2019_depthsurf", {"so_mean": "salinity_mean_psu"},
        get=fake_get, radii=(0.1, 0.5),
    )
    assert len(calls) == 2
    assert vals == {"salinity_mean_psu": 33.5}
    assert snap_km is not None and snap_km > 0


def test_unique_sites_deduplicates_multi_run_plants(tmp_path: Path):
    repo = tmp_path / "repo"
    (repo / "metadata").mkdir(parents=True)
    with (repo / "metadata" / "samples.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample_id", "dataset", "site", "site_name", "country", "region", "role", "lat", "lon", "include"])
        w.writerows([
            ("A", "d1", "S1", "Site 1", "USA", "NE Pacific", "population", "10.0", "-120.0", "yes"),
            ("A", "d1", "S1", "Site 1", "USA", "NE Pacific", "population", "10.0", "-120.0", "yes"),
            ("B", "d1", "S1", "Site 1", "USA", "NE Pacific", "population", "12.0", "-122.0", "yes"),
            ("C", "d1", "S2", "Site 2", "USA", "NE Pacific", "population", "", "", "yes"),
            ("D", "d1", "S3", "Site 3", "USA", "NE Pacific", "population", "10.0", "-120.0", "no"),
        ])
    sites = environment.unique_sites(repo)
    assert len(sites) == 1
    assert sites[0]["n_plants"] == 2
    assert sites[0]["lat"] == pytest.approx(11.0)
    assert sites[0]["lon"] == pytest.approx(-121.0)


def test_committed_environment_table_is_valid_and_sensible():
    assert environment.check_table(REPO_ROOT) == []
    with (REPO_ROOT / environment.ENV_TABLE).open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 84
    by = {(r["dataset"], r["site"]): r for r in rows}
    sd = by[("jgi_range_wide", "SD")]
    asl = by[("jgi_range_wide", "ASL")]
    angso = by[("finland_clone_modules", "Angso")]
    bb = by[("jgi_range_wide", "BB")]
    assert float(sd["sst_mean_c"]) > float(asl["sst_mean_c"])
    assert float(angso["salinity_mean_psu"]) < float(bb["salinity_mean_psu"])


def test_cli_check_offline(monkeypatch):
    monkeypatch.setenv("ZOSTERA_REPO", str(REPO_ROOT))
    res = CliRunner().invoke(main, ["environment", "--check"])
    assert res.exit_code == 0, res.output
    assert "ok:" in res.output
