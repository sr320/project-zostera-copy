"""Offline tests for `zostera build-dashboard` (src/zostera/dashboard.py)."""
from __future__ import annotations

import json
import shutil
from datetime import datetime, timezone
from pathlib import Path

import pytest
from click.testing import CliRunner

from zostera.cli import main
from zostera.dashboard import build, coast, load_phases, mirror_summary, results_summary, sites_by_coast

REPO_ROOT = Path(__file__).resolve().parents[1]
HEADER = ["run_accession", "study_accession", "sample_accession", "scientific_name", "library_strategy",
          "library_source", "library_layout", "instrument_platform", "base_count", "country", "lat", "lon",
          "collection_date", "study_title"]
WGS = ["WGS", "GENOMIC", "PAIRED", "ILLUMINA"]
OTHER = ["OTHER", "GENOMIC", "PAIRED", "ILLUMINA"]
ZM = "Zostera marina"


def _inv(path: Path, rows: list[list[str]]) -> None:
    path.write_text("\t".join(HEADER) + "\n" + "".join("\t".join(r) + "\n" for r in rows))


@pytest.fixture
def repo(tmp_path):
    r = tmp_path / "repo"
    (r / "data").mkdir(parents=True)
    (r / "metadata").mkdir()
    shutil.copy(REPO_ROOT / "data" / "data_host.yaml", r / "data")
    shutil.copy(REPO_ROOT / "data" / "phases.yaml", r / "data")
    (r / "data" / "mirror_projects.yaml").write_text(
        "library_strategies: [WGS, OTHER]\nplatforms: [ILLUMINA]\nlibrary_sources: [GENOMIC]\n"
        "taxids: [29655, 419131, 3410003]\n"
        "projects:\n  - accession: PRJA\n    note: a\n"
        "  - {accession: PRJP1, note: SD601}\n  - {accession: PRJP2, note: SD602}\n"
        "  - {accession: PRJP3, note: ZM1201}\n"
        "  - accession: PRJB\n    note: b\n")
    panel = "Zostera marina {} Resequencing"
    # An older inventory that must be ignored in favour of the newer one.
    _inv(r / "metadata" / "ena-runs-zostera-marina-2026-01-01.tsv",
         [["OLD1", "PRJA", "S0", ZM, *WGS, "100", "Norway", "", "", "", "t"]])
    _inv(r / "metadata" / "ena-runs-zostera-marina-2026-12-01.tsv", [
        ["R1", "PRJA", "SA1", ZM, *WGS, "1000000000", "Finland", "60.11", "21.71", "", "t"],
        ["R2", "PRJA", "SA1", ZM, *WGS, "1000000000", "Finland", "60.12", "21.72", "", "t"],   # same plant, same site
        ["R3", "PRJA", "SA2", ZM, "RNA-Seq", "TRANSCRIPTOMIC", "PAIRED", "ILLUMINA", "5", "", "", "", "", "t"],
        ["P1", "PRJP1", "SP1", ZM, *OTHER, "1000000000", "USA: California", "32.71", "-117.22", "", panel.format("SD601")],
        ["P2", "PRJP2", "SP2", ZM, *OTHER, "1000000000", "USA: California", "32.71", "-117.22", "", panel.format("SD602")],
        ["P3", "PRJP3", "SP3", ZM, *OTHER, "1000000000", "Norway: Fauske", "67.27", "15.26", "", panel.format("ZM1201")],
        ["X1", "PRJX", "SX", ZM, *WGS, "1", "", "", "", "", "t"],                     # project not configured
    ])
    _inv(r / "metadata" / "ena-runs-zosteraceae-other-2026-12-01.tsv", [
        ["B1", "PRJB", "SB1", "Zostera marina x Zostera pacifica", *WGS, "2000000000", "USA", "38.3", "-123.05", "", "t"],
        ["B2", "PRJB", "SB2", "Zostera pacifica", *WGS, "2000000000", "", "", "", "", "t"],
        ["B3", "PRJB", "SB3", "Zostera japonica", *WGS, "2000000000", "", "", "", "", "t"],   # not in scope
    ])
    return r


def _files(runs):
    return [{"run_accession": run, "file": f"{run}_{m}.fastq.gz", "md5": f"md5-{run}-{m}", "bytes": "1000000000"}
            for run in runs for m in (1, 2)]


def _row(run, m, md5, source="ncbi_sra", date="2026-12-01"):
    return {"run_accession": run, "file": f"{run}_{m}.fastq.gz", "md5": "local", "ena_md5": md5,
            "bytes": "1000000000", "source": source, "mirrored_on": date}


def _ledger(runs, **kw):
    return {f"{r}_{m}.fastq.gz": _row(r, m, f"md5-{r}-{m}", **kw) for r in runs for m in (1, 2)}


WANTED = {"PRJA": _files(["R1", "R2"]), "PRJP1": _files(["P1"]), "PRJP2": _files(["P2"]),
          "PRJP3": _files(["P3"]), "PRJB": _files(["B1", "B2"])}
NOW = datetime(2026, 12, 1, tzinfo=timezone.utc)


def test_build_counts_in_scope_runs_and_rolls_up_the_panel(repo):
    data = build(repo, wanted=WANTED, ledgers={a: {} for a in WANTED}, repo_url="u",
                 url_base="https://host/x", now=NOW)
    assert [p["accession"] for p in data["projects"]] == ["PRJA", "JGI panel", "PRJB"]
    a, panel, b = data["projects"]
    assert a["runs"] == 2 and a["plants"] == 1 and a["species"] == {"Z. marina": 2}
    assert a["mirror_url"] == "https://host/x/raw/PRJA/"
    assert b["species"] == {"hybrid": 1, "Z. pacifica": 1}
    assert panel["bioprojects"] == 3 and panel["plants"] == 3 and panel["files_planned"] == 6
    assert [(s["accession"], s["note"], s["plants"]) for s in panel["sites"]] == [
        ("California, USA (SD)", "SD601–SD602", 2), ("Fauske, Norway", "ZM1201", 1)]
    t = data["totals"]
    assert t["projects"] == 5 and t["rows"] == 3 and t["runs"] == 7 and t["plants"] == 6
    assert t["runs_by_species"] == {"Z. marina": 5, "hybrid": 1, "Z. pacifica": 1}
    assert t["gb_planned"] == 14.0 and t["files_planned"] == 14 and t["countries"] == 3
    assert data["ena_available"] and data["mirror_available"]
    assert [p["id"] for p in data["phases"]][:2] == ["0", "0b"]


def test_mirror_progress_and_state(repo):
    files = _files(["R1", "R2"])
    ledger = {r["file"]: r for r in [
        _row("R1", 1, "md5-R1-1"), _row("R1", 2, "md5-R1-2", source="fastq_ftp", date="2026-12-02"),
        _row("R2", 1, "stale-md5"),          # ENA changed it since: not counted
    ]}
    assert mirror_summary(files, ledger) == {"files": 2, "gb_of_planned": 2.0, "gb": 2.0, "runs": 1, "from_ncbi": 1,
                                             "from_ena": 1, "last_mirrored": "2026-12-02"}
    ledgers = {"PRJA": ledger, "PRJP1": _ledger(["P1"]), "PRJP2": {}, "PRJP3": _ledger(["P3"]),
               "PRJB": _ledger(["B1", "B2"])}
    data = build(repo, wanted=WANTED, ledgers=ledgers, repo_url="u", url_base=None, now=NOW)
    a, panel, b = data["projects"]
    assert [a["state"], panel["state"], b["state"]] == ["mirroring", "mirroring", "complete"]
    assert panel["complete_projects"] == 2 and panel["mirror"]["files"] == 4
    assert [s["state"] for s in panel["sites"]] == ["mirroring", "complete"]
    # Complete BioProjects: PRJB and two panel plants.
    assert data["totals"]["projects_complete"] == 3 and data["totals"]["mirrored_gb"] == 10.0


def test_unreadable_sources_are_flagged_not_guessed(repo):
    data = build(repo, wanted={a: None for a in WANTED}, ledgers=None, repo_url="u", url_base=None, now=NOW)
    assert not data["ena_available"] and not data["mirror_available"]
    assert all(p["mirror"] is None and p["gb_planned"] is None for p in data["projects"])
    assert data["totals"]["planned_complete"] is False


def test_sites_are_placed_on_coastlines_by_longitude(repo):
    data = build(repo, wanted=WANTED, ledgers=None, repo_url="u", url_base=None, now=NOW)
    sp = data["space"]
    got = {(s["coast"], s["lat"]): (s["plants"], s["projects"], s["place"]) for s in sp["sites"]}
    assert got == {
        ("NE Atlantic, Baltic, Mediterranean", 60.1): (1, 1, "Finland"),
        ("NE Atlantic, Baltic, Mediterranean", 67.3): (1, 1, "Fauske, Norway"),
        ("NE Pacific", 32.7): (2, 2, "California, USA"),
        ("NE Pacific", 38.3): (1, 1, "USA"),
    }
    assert sp["unplaced"] == 1           # the Z. pacifica plant has no coordinates
    assert coast(-70) == "NW Atlantic" and coast(140) == "NW Pacific" and coast(80) is None


def test_plant_with_some_runs_located_is_not_unplaced():
    runs = [{"run_accession": "R1", "study_accession": "P", "sample_accession": "S", "lat": "60", "lon": "20",
             "country": "Finland"},
            {"run_accession": "R2", "study_accession": "P", "sample_accession": "S", "lat": "", "lon": "",
             "country": ""}]
    assert sites_by_coast(runs)["unplaced"] == 0


def test_cli_offline(repo, tmp_path, monkeypatch):
    monkeypatch.setenv("ZOSTERA_REPO", str(repo))
    out = tmp_path / "site" / "data.json"
    res = CliRunner().invoke(main, ["build-dashboard", "--no-ena", "--no-mirror", "--out", str(out)])
    assert res.exit_code == 0, res.output
    data = json.loads(out.read_text())
    assert data["totals"]["projects"] == 5 and not data["mirror_available"]


def _qc(sample, bp, region, site, flags="", depth="40.1"):
    return {"sample_id": sample, "bioproject": bp, "site": site, "site_name": "Somewhere", "country": "USA",
            "region": region, "nuclear_depth_q0": depth, "mapped_pct": "98.123", "duplication_pct": "3.456",
            "downsampled_to": "", "flags": flags}


def _cn(sample, tier, median, busco):
    return {"sample": sample, "tier": tier, "genome_median_cn": median, "genome_cn_mad": "0.18",
            "busco_frac_cn_1.5_2.5": busco}


def test_results_join_qc_and_q20_copy_number_by_plant():
    qc = [_qc("SD608", "P2", "NE Pacific", "SD", flags="low_mapping"),
          _qc("ZM1", "P3", "NE Atlantic, Baltic, Mediterranean", "ZM"),
          _qc("BB501", "P1", "NE Pacific", "BB", depth="NA")]
    cn = [_cn("BB501", "q0", "1.99", "0.90"), _cn("BB501", "q20", "1.937", "0.9811"),
          _cn("SD608", "q20", "1.92", "0.95")]
    r = results_summary(qc, cn, qc_url="https://g/qc.tsv")
    assert [p["sample_id"] for p in r["plants"]] == ["BB501", "SD608", "ZM1"]   # by coastline, site, plant
    bb = r["plants"][0]
    assert bb["genome_median_cn"] == 1.937 and bb["busco_pct"] == 98.1 and bb["nuclear_depth"] is None
    assert bb["mapped_pct"] == 98.1 and bb["flags"] == []
    assert r["plants"][1]["flags"] == ["low_mapping"]
    assert r["plants"][2]["genome_median_cn"] is None                         # no fit yet
    assert (r["flagged"], r["with_cn"], r["qc_url"], r["tier"]) == (1, 2, "https://g/qc.tsv", "q20")
    assert results_summary(None, cn) is None


def test_build_carries_results(repo):
    res = results_summary([_qc("BB501", "P1", "NE Pacific", "BB")], [])
    data = build(repo, wanted=WANTED, ledgers=None, repo_url="u", url_base=None, now=NOW, results=res)
    assert data["results"] is res and data["totals"]["plants_aligned"] == 1
    data = build(repo, wanted=WANTED, ledgers=None, repo_url="u", url_base=None, now=NOW)
    assert data["results"] is None and data["totals"]["plants_aligned"] == 0


def test_progress_uses_ena_sizes_not_gannets():
    files = _files(["R1", "R2"])
    ledger = {k: {**v, "bytes": "1500000000"} for k, v in _ledger(["R1"]).items()}   # compressed less tightly
    m = mirror_summary(files, ledger)
    assert (m["gb"], m["gb_of_planned"]) == (3.0, 2.0)


def test_aligned_plants_are_counted_per_study_and_panel_site(repo):
    res = results_summary([_qc("SD601", "PRJP1", "NE Pacific", "SD"), _qc("ZM1201", "PRJP3", "NE Atlantic", "ZM"),
                           _qc("A1", "PRJA", "Baltic", "F")], [])
    data = build(repo, wanted=WANTED, ledgers=None, repo_url="u", url_base=None, now=NOW, results=res)
    a, panel, b = data["projects"]
    assert (a["aligned"], panel["aligned"], b["aligned"]) == (1, 2, 0)
    assert [s["aligned"] for s in panel["sites"]] == [1, 1] and "members" not in panel


def test_each_region_is_one_block_in_the_results():
    qc = [_qc("Z1", "P1", "Mediterranean", "ZM-Algeria"), _qc("Z2", "P2", "NE Atlantic", "ZM-Amsterdam"),
          _qc("Z3", "P3", "Mediterranean", "ZM-Frontignan"), _qc("J1", "P4", "NW Pacific", "JN")]
    got = [p["region"] for p in results_summary(qc, [])["plants"]]
    assert got == ["NE Atlantic", "Mediterranean", "Mediterranean", "NW Pacific"]


def test_phase_notes_are_read_to_their_end():
    """An unquoted " #" starts a YAML comment and once hid half of a note."""
    for ph in load_phases(REPO_ROOT):
        assert ph["note"].rstrip().endswith("."), ph["id"]
