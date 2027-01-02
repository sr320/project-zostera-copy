"""Offline tests for `zostera call-samplesheet` (src/zostera/callsheet.py)."""
from __future__ import annotations

import csv
import shutil
from pathlib import Path

import pytest
from click.testing import CliRunner

from zostera import callsheet
from zostera.cli import main

REPO_ROOT = Path(__file__).resolve().parents[1]

SAMPLES_ROWS = [
    ("P_DS", "PRJA", "jgi_range_wide", "population", "PAIRED", "yes"),
    ("P_DS", "PRJA", "jgi_range_wide", "population", "PAIRED", "yes"),   # second run, same plant
    ("P_FULL", "PRJA", "jgi_range_wide", "population", "PAIRED", "yes"),
    ("P_SE", "PRJB", "other_ds", "population", "SINGLE", "yes"),
    ("P_MIX", "PRJB", "other_ds", "population", "SINGLE", "yes"),
    ("P_MIX", "PRJB", "other_ds", "population", "PAIRED", "yes"),         # mixed -> PAIRED
    ("P_DROP", "PRJA", "jgi_range_wide", "population", "PAIRED", "no"),   # excluded run
    ("P_POOL", "PRJNA891275", "canada_atlantic", "pool", "PAIRED", "yes"),
    ("P_MISS", "PRJA", "jgi_range_wide", "population", "PAIRED", "yes"),  # absent from QC table
    ("P_FLAG", "PRJA", "jgi_range_wide", "population", "PAIRED", "yes"),
    ("P_LOWD", "PRJA", "jgi_range_wide", "population", "PAIRED", "yes"),
]

QC_HEADER = ["sample_id", "bioproject", "nuclear_depth_q0", "downsampled_to", "flags"]
QC_ROWS = [
    ("P_DS", "PRJA", "95.2", "40,30,15,8", ""),
    ("P_FULL", "PRJA", "32.1", "", ""),
    ("P_SE", "PRJB", "25.0", "", ""),
    ("P_MIX", "PRJB", "NA", "", ""),
    ("P_POOL", "PRJNA891275", "120.0", "40", ""),
    ("P_FLAG", "PRJA", "40.5", "", "low_mapping"),
    ("P_LOWD", "PRJA", "7.8", "", "low_depth;low_mapping"),
]


def _write_qc(path: Path, rows=QC_ROWS) -> Path:
    with path.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(QC_HEADER)
        w.writerows(rows)
    return path


@pytest.fixture
def repo(tmp_path: Path) -> Path:
    r = tmp_path / "repo"
    (r / "data").mkdir(parents=True)
    (r / "metadata").mkdir()
    shutil.copy(REPO_ROOT / "data" / "data_host.yaml", r / "data")
    (r / "data" / "reference").mkdir()
    shutil.copy(REPO_ROOT / "data" / "reference" / "genome_assemblies.yaml", r / "data" / "reference")
    with (r / "metadata" / "samples.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample_id", "bioproject", "dataset", "role", "layout", "include"])
        w.writerows(SAMPLES_ROWS)
    return r


def test_select_plants_and_layout(repo: Path):
    plants = callsheet.select_plants(repo, all_plants=True)
    by = {p["sample_id"]: p for p in plants}
    assert "P_DROP" not in by
    assert by["P_SE"]["layout"] == "SINGLE"
    assert by["P_MIX"]["layout"] == "PAIRED"
    assert by["P_POOL"]["role"] == "pool"
    assert len(callsheet.select_plants(repo, accessions=["PRJB"])) == 2
    assert len(callsheet.select_plants(repo, datasets=["canada_atlantic"])) == 1
    with pytest.raises(callsheet.CallSheetError, match="cannot combine"):
        callsheet.select_plants(repo, accessions=["PRJA"], all_plants=True)
    with pytest.raises(callsheet.CallSheetError, match="give --accession"):
        callsheet.select_plants(repo)
    with pytest.raises(callsheet.CallSheetError, match="unknown dataset"):
        callsheet.select_plants(repo, datasets=["nope"])


def test_build_pools_downsampling_and_flags(repo: Path, tmp_path: Path):
    qc = callsheet.read_qc_text(_write_qc(tmp_path / "qc.tsv").read_text())
    plants = callsheet.select_plants(repo, all_plants=True)

    rows, notes = callsheet.build(plants, qc, "ASM", downsample_target=40)
    by = {r["sample_id"]: r for r in rows}
    assert "P_POOL" not in by and "P_MISS" not in by
    assert by["P_DS"]["cram"] == "P_DS.ASM.ds40.cram"
    assert by["P_DS"]["crai"] == "P_DS.ASM.ds40.cram.crai"
    assert by["P_FULL"]["cram"] == "P_FULL.ASM.cram"
    assert by["P_MIX"]["nuclear_depth"] == ""
    assert any("pooled sample(s) left out" in n for n in notes)
    assert any("using ds40 CRAM" in n for n in notes)
    assert any("not yet aligned" in n for n in notes)

    rows_full, _ = callsheet.build(plants, qc, "ASM", include_pools=True, downsample_target=0)
    by_full = {r["sample_id"]: r for r in rows_full}
    assert "P_POOL" in by_full
    assert by_full["P_DS"]["cram"] == "P_DS.ASM.cram"
    assert by_full["P_POOL"]["cram"] == "P_POOL.ASM.cram"

    rows_noflag, _ = callsheet.build(plants, qc, "ASM", exclude_flagged=True)
    assert "P_FLAG" not in {r["sample_id"] for r in rows_noflag}
    assert "P_LOWD" not in {r["sample_id"] for r in rows_noflag}

    rows_nolowd, _ = callsheet.build(plants, qc, "ASM", exclude_flags=["low_depth"])
    ids = {r["sample_id"] for r in rows_nolowd}
    assert "P_LOWD" not in ids and "P_FLAG" in ids


def test_cli_offline_skip_called_local_and_remote(repo: Path, tmp_path: Path, monkeypatch):
    monkeypatch.setenv("ZOSTERA_REPO", str(repo))
    qc_file = _write_qc(tmp_path / "alignment_qc.Zmarina_668_v3.1.tsv")

    # Local --skip-called before --limit
    res_dir = tmp_path / "results"
    marker = res_dir / "evidence" / "PRJA" / "P_DS" / "P_DS.Zmarina_668_v3.1.snps.g.vcf.gz"
    marker.parent.mkdir(parents=True)
    marker.write_bytes(b"")

    out = tmp_path / "sheet.tsv"
    r = CliRunner().invoke(main, [
        "call-samplesheet", "--all", "--qc", str(qc_file), "--results", str(res_dir),
        "--skip-called", "--limit", "2", "--out", str(out),
    ])
    assert r.exit_code == 0, r.output
    got = list(csv.DictReader(out.open(), delimiter="\t"))
    assert list(got[0]) == callsheet.COLUMNS
    assert [row["sample_id"] for row in got] == ["P_FLAG", "P_FULL"]

    # Remote --skip-called using mocked url_exists
    monkeypatch.setattr("zostera.net.url_exists", lambda u: "/P_FLAG/" in u or "/P_DS/" in u)
    out2 = tmp_path / "sheet_remote.tsv"
    r2 = CliRunner().invoke(main, [
        "call-samplesheet", "--all", "--qc", str(qc_file),
        "--skip-called", "--full-depth", "--limit", "2", "--out", str(out2),
    ])
    assert r2.exit_code == 0, r2.output
    got2 = list(csv.DictReader(out2.open(), delimiter="\t"))
    assert [row["sample_id"] for row in got2] == ["P_FULL", "P_LOWD"]
    assert all(".ds40." not in row["cram"] for row in got2)


def test_cli_with_committed_samples_excludes_prjna891275(tmp_path: Path, monkeypatch):
    monkeypatch.setenv("ZOSTERA_REPO", str(REPO_ROOT))
    qc_file = _write_qc(
        tmp_path / "qc.tsv",
        [
            ("JS201", "PRJNA463024", "26.0", "", ""),
            ("MASI_1", "PRJNA891275", "101.0", "40", ""),
        ],
    )
    out = tmp_path / "real.tsv"
    r = CliRunner().invoke(main, [
        "call-samplesheet", "--accession", "PRJNA463024", "--accession", "PRJNA891275",
        "--qc", str(qc_file), "--out", str(out),
    ])
    assert r.exit_code == 0, r.output
    got = list(csv.DictReader(out.open(), delimiter="\t"))
    assert [row["sample_id"] for row in got] == ["JS201"]
    assert "pooled sample(s) left out" in r.output
