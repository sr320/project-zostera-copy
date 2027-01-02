"""Offline tests for `zostera candidates` (src/zostera/candidates.py)."""
from __future__ import annotations

import csv
from pathlib import Path

from click.testing import CliRunner

from zostera import candidates
from zostera.cli import main

REPO_ROOT = Path(__file__).resolve().parents[1]

SAMPLE_ANN = """#pacId\tlocusName\ttranscriptName\tpeptideName\tPfam\tPanther\tec\tKOG\tKO\tGO\tBest-hit-arabi-name\tBest-hit-arabi-defline\tBest-hit-clamy-name\tBest-hit-clamy-defline\tBest-hit-rice-name\tBest-hit-rice-defline
PAC:1\tZosma01g00010\tZosma01g00010.1\tZosma01g00010\tPF00447\t\t\t\t\tGO:0003700\tAT1G01010\tHSF-like\t\t\t\t
PAC:2\tZosma01g00010\tZosma01g00010.2\tZosma01g00010\tPF00012\t\t\t\t\tGO:0005524\tAT1G01010\tHSF-like\t\t\t\t
PAC:3\tZosma05g00020\tZosma05g00020.1\tZosma05g00020\tPF01379,PF99999\t\t\t\t\tGO:0004418\tAT5G08280\tHEMC\t\t\t\t
"""


def test_parse_annotation_collapses_by_locus():
    ann = candidates.parse_annotation_info(SAMPLE_ANN)
    assert set(ann) == {"Zosma01g00010", "Zosma05g00020"}
    assert ann["Zosma01g00010"]["pfams"] == {"PF00447", "PF00012"}
    assert ann["Zosma01g00010"]["go_terms"] == {"GO:0003700", "GO:0005524"}
    assert ann["Zosma05g00020"]["arabi_hit"] == "AT5G08280"


def test_build_rows_matches_pfams_and_sorts():
    cfg = {
        "gene_families": [
            {"axis": "heat", "family": "hsf", "pfams": ["PF00447"]},
            {"axis": "light", "family": "hemc", "pfams": ["PF01379"]},
        ]
    }
    coords = {
        "Zosma01g00010": {"chrom": "Chr01", "start": "100", "end": "500", "strand": "+"},
        "Zosma05g00020": {"chrom": "Chr05", "start": "200", "end": "900", "strand": "-"},
    }
    rows = candidates.build_rows(cfg, candidates.parse_annotation_info(SAMPLE_ANN), coords)
    assert [(r["axis"], r["family"], r["gene_id"], r["matched_pfams"]) for r in rows] == [
        ("heat", "hsf", "Zosma01g00010", "PF00447"),
        ("light", "hemc", "Zosma05g00020", "PF01379"),
    ]


def test_committed_candidate_table_is_valid():
    assert candidates.check_table(REPO_ROOT) == []
    with (REPO_ROOT / candidates.TABLE).open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    by_fam: dict[str, list[dict]] = {}
    for r in rows:
        by_fam.setdefault(r["family"], []).append(r)

    cfg = candidates.load_config(REPO_ROOT)
    assert set(by_fam) == {f["family"] for f in cfg["gene_families"]}
    assert len(by_fam["pebp_ft_tfl1"]) == 13
    assert len(by_fam["hsf"]) == 11
    assert len(by_fam["nlr_nb_arc"]) == 20
    hemc = [r for r in by_fam["chlorophyll_heme_biosynthesis"] if "PF01379" in r["matched_pfams"]]
    assert hemc and all(r["chrom"] == "Chr05" for r in hemc)


def test_cli_check_offline(monkeypatch):
    monkeypatch.setenv("ZOSTERA_REPO", str(REPO_ROOT))
    res = CliRunner().invoke(main, ["candidates", "--check"])
    assert res.exit_code == 0, res.output
    assert "ok:" in res.output
