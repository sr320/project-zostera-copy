"""Offline tests for `zostera truthset-samplesheet` (src/zostera/truthset.py)."""
from __future__ import annotations

import csv
from pathlib import Path

import pytest
from click.testing import CliRunner

from zostera import truthset
from zostera.cli import main

REPO_ROOT = Path(__file__).resolve().parents[1]


def test_default_preset():
    assert truthset.default_preset("Zostera marina") == "asm5"
    assert truthset.default_preset("Zostera pacifica") == "asm10"
    assert truthset.default_preset("Zostera marina x Zostera pacifica") == "asm10"


def test_figshare_eleven_assemblies_no_check_exists():
    rows, notes = truthset.build(REPO_ROOT, source="figshare", check_exists=False)
    assert len(rows) == 11
    assert sum(r["preset"] == "asm5" for r in rows) == 7
    assert sum(r["preset"] == "asm10" for r in rows) == 4
    assert sum(r["level"] == "chromosome" for r in rows) == 4
    assert sum(r["level"] == "contig" for r in rows) == 7
    assert "Zmarina_668_v3.1" not in {r["assembly_id"] for r in rows}
    assert not notes


def test_reserved_assemblies_skipped_by_default():
    rows, notes = truthset.build(REPO_ROOT, source="ncbi", check_exists=False)
    ids = {r["assembly_id"] for r in rows}
    assert "laZosMari18_p1.1" not in ids and "laZosMari18_a1.1" not in ids
    assert any("reserved" in n for n in notes)

    rows_inc, _ = truthset.build(REPO_ROOT, source="ncbi", include_reserved=True, check_exists=False)
    ids_inc = {r["assembly_id"] for r in rows_inc}
    assert {"laZosMari18_p1.1", "laZosMari18_a1.1"} <= ids_inc


def test_check_exists_filters_unfetched_assemblies(tmp_path: Path):
    ref_dir = tmp_path / "reference"
    fetched = ref_dir / "Zmar913-Mar3" / "genomic.fna"
    fetched.parent.mkdir(parents=True)
    fetched.write_text(">Chr01\nACGT\n", encoding="utf-8")

    rows, notes = truthset.build(REPO_ROOT, reference_dir=ref_dir, source="figshare", check_exists=True)
    assert [r["assembly_id"] for r in rows] == ["Zmar913-Mar3"]
    assert rows[0]["fasta"] == str(fetched)
    assert any("not fetched" in n for n in notes)

    with pytest.raises(truthset.TruthsetError, match="unknown assembly"):
        truthset.build(REPO_ROOT, assemblies=["DOES_NOT_EXIST"])


def test_cli_truthset_samplesheet(tmp_path: Path, monkeypatch):
    monkeypatch.setenv("ZOSTERA_REPO", str(REPO_ROOT))
    out = tmp_path / "truthset.tsv"
    res = CliRunner().invoke(main, [
        "truthset-samplesheet", "--source", "figshare", "--no-check-exists", "--out", str(out),
    ])
    assert res.exit_code == 0, res.output
    got = list(csv.DictReader(out.open(encoding="utf-8"), delimiter="\t"))
    assert list(got[0]) == truthset.COLUMNS
    assert len(got) == 11
