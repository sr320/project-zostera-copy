"""Offline tests for `zostera genets` (src/zostera/genets.py)."""
from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path

import numpy as np
import pytest
from click.testing import CliRunner

from zostera import genets
from zostera.cli import main


def _write_vcf(path: Path, samples: list[str], records: list[tuple[str, int, str, str, str, str, list[str]]]) -> Path:
    lines = [
        "##fileformat=VCFv4.2",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples),
    ]
    for chrom, pos, ref, alt, filt, fmt, calls in records:
        lines.append("\t".join([chrom, str(pos), ".", ref, alt, "50", filt, ".", fmt, *calls]))
    text = "\n".join(lines) + "\n"
    if path.suffix == ".gz":
        with gzip.open(path, "wt", encoding="utf-8") as fh:
            fh.write(text)
    else:
        path.write_text(text, encoding="utf-8")
    return path


def _fmt_gt(g: int, dp: int = 20, gq: int = 40) -> str:
    if g < 0:
        return f"./.:{dp}:{gq}"
    gt = {0: "0/0", 1: "0/1", 2: "1/1"}[g]
    return f"{gt}:{dp}:{gq}"


def test_pairwise_identity_exact_values():
    # 4 sites x 3 samples:
    # site0: 0, 0, 2
    # site1: 0, 1, 1
    # site2: 1, 1, 1
    # site3: 2, -1, 0
    G = np.array([
        [0, 0, 2],
        [0, 1, 1],
        [1, 1, 1],
        [2, -1, 0],
    ], dtype=np.int8)
    pw = genets.pairwise_identity(G)
    # s0 vs s1: shared=3 (sites 0,1,2); exact=2 (0,2), one_diff=1 (1), opp_hom=0
    assert pw["shared"][0, 1] == 3
    assert pw["gt_concordance"][0, 1] == pytest.approx(2 / 3)
    assert pw["ibs"][0, 1] == pytest.approx(2.5 / 3)
    assert pw["hom_mismatch"][0, 1] == pytest.approx(0.0)
    # s0 vs s2: shared=4; exact=1 (site2), one_diff=1 (site1), opp_hom=2 (sites 0,3)
    assert pw["shared"][0, 2] == 4
    assert pw["gt_concordance"][0, 2] == pytest.approx(0.25)
    assert pw["ibs"][0, 2] == pytest.approx(1.5 / 4)
    assert pw["hom_mismatch"][0, 2] == pytest.approx(0.5)


def test_read_vcf_filters_dp_gq_multiallelic_and_invariant(tmp_path: Path):
    vcf = _write_vcf(
        tmp_path / "test.vcf.gz",
        ["A", "B", "C", "POOL1"],
        [
            ("chr1", 10, "A", "G", "PASS", "GT:DP:GQ", ["0/0:20:40", "0/1:20:40", "1/1:20:40", "0/1:20:40"]),
            ("chr1", 20, "A", "G", "PASS", "GT:DP:GQ", ["0/0:2:40", "0/0:20:40", "0/0:20:40", "0/0:20:40"]),   # invariant after DP
            ("chr1", 30, "A", "G,T", "PASS", "GT:DP:GQ", ["0/0:20:40", "0/1:20:40", "1/1:20:40", "0/1:20:40"]), # multiallelic
            ("chr1", 40, "AT", "A", "PASS", "GT:DP:GQ", ["0/0:20:40", "0/1:20:40", "1/1:20:40", "0/1:20:40"]),  # indel
            ("chr1", 50, "C", "T", "LowQual", "GT:DP:GQ", ["0/0:20:40", "0/1:20:40", "1/1:20:40", "0/1:20:40"]),
            ("chr1", 60, "C", "T", ".", "GT:DP:GQ", ["0/0:20:5", "0/1:20:40", "1/1:20:40", "0/1:20:40"]),       # A masked by GQ
        ],
    )
    samples, G, stats = genets.read_vcf_genotypes(vcf, min_dp=5, min_gq=20, exclude_samples={"POOL1"}, min_call_rate=0.5)
    assert samples == ["A", "B", "C"]
    assert stats["records_read"] == 6
    assert stats["biallelic_snps"] == 3
    assert stats["sites_kept"] == 2
    assert G[0].tolist() == [0, 1, 2]
    assert G[1].tolist() == [-1, 1, 2]


def test_assign_genets_clustering_representative_and_warnings():
    samples = ["A1", "A2", "A3", "B1", "B2", "U1", "U2"]
    n = len(samples)
    shared = np.full((n, n), 1000, dtype=np.int64)
    ibs = np.full((n, n), 0.70, dtype=np.float64)
    gt_conc = np.full((n, n), 0.45, dtype=np.float64)
    hom_mm = np.full((n, n), 0.15, dtype=np.float64)
    np.fill_diagonal(ibs, 1.0)
    np.fill_diagonal(gt_conc, 1.0)
    np.fill_diagonal(hom_mm, 0.0)

    def link(i: int, j: int, val_ibs: float, mm: float = 0.0):
        ibs[i, j] = ibs[j, i] = val_ibs
        gt_conc[i, j] = gt_conc[j, i] = max(0.0, val_ibs - 0.02)
        hom_mm[i, j] = hom_mm[j, i] = mm

    # Clone A: A1-A2 high, A2-A3 high, but A1-A3 dropped to 0.90 -> suspicious chaining
    link(0, 1, 0.98)
    link(1, 2, 0.97)
    link(0, 2, 0.90)
    # Clone B: B1-B2 high, split expected_genet with U1
    link(3, 4, 0.99)

    metadata = {
        "A1": {"bioproject": "P1", "dataset": "d1", "site": "S1", "region": "Baltic", "expected_genet": "E_A", "sample_depth_x": "100"},
        "A2": {"bioproject": "P1", "dataset": "d1", "site": "S1", "region": "Baltic", "expected_genet": "E_A", "sample_depth_x": "50"},
        "A3": {"bioproject": "P1", "dataset": "d1", "site": "S2", "region": "Baltic", "expected_genet": "E_OTHER", "sample_depth_x": "20"},
        "B1": {"bioproject": "P2", "dataset": "d2", "site": "S3", "region": "NE Pacific", "expected_genet": "E_B", "sample_depth_x": "30"},
        "B2": {"bioproject": "P2", "dataset": "d2", "site": "S3", "region": "NE Pacific", "expected_genet": "E_B", "sample_depth_x": "60"},
        "U1": {"bioproject": "P2", "dataset": "d2", "site": "S3", "region": "NE Pacific", "expected_genet": "E_B", "sample_depth_x": "25"},
        "U2": {"bioproject": "P2", "dataset": "d2", "site": "S3", "region": "NE Pacific", "expected_genet": "", "sample_depth_x": "25"},
    }
    # A1 is deeper but flagged -> A2 must be chosen as representative for Clone A.
    # B1 has higher nuclear_depth_q20 than B2 even though nominal sample_depth_x is lower.
    qc = {
        "A1": {"nuclear_depth_q20": "90.0", "flags": "low_mapping"},
        "A2": {"nuclear_depth_q20": "45.0", "flags": ""},
        "A3": {"nuclear_depth_q20": "15.0", "flags": ""},
        "B1": {"nuclear_depth_q20": "55.0", "flags": ""},
        "B2": {"nuclear_depth_q20": "40.0", "flags": ""},
    }
    pw = {"shared": shared, "ibs": ibs, "gt_concordance": gt_conc, "hom_mismatch": hom_mm}
    rows, pairs, summary = genets.assign_genets(samples, pw, metadata, qc, genets.GenetParams())
    by = {r["sample_id"]: r for r in rows}

    assert by["A1"]["genet_id"] == by["A2"]["genet_id"] == by["A3"]["genet_id"]
    assert by["A2"]["is_representative"] == "yes" and by["A1"]["is_representative"] == "no"
    assert by["B1"]["genet_id"] == by["B2"]["genet_id"] != by["U1"]["genet_id"]
    assert by["B1"]["is_representative"] == "yes"
    assert summary["genets"] == 4
    assert summary["clonal_genets"] == 2
    assert summary["singleton_genets"] == 2
    assert len(summary["suspicious_clusters"]) == 1
    assert len(summary["cross_site_genets"]) == 1
    assert "E_B" in summary["expected_genets_split"]
    assert len(summary["expected_genets_merged"]) == 1
    assert all(p["same_genet"] == "yes" or float(p["ibs"]) >= 0.85 for p in pairs)


def test_cli_end_to_end_synthetic_vcf(tmp_path: Path, monkeypatch):
    repo = tmp_path / "repo"
    (repo / "metadata").mkdir(parents=True)
    with (repo / "metadata" / "samples.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample_id", "bioproject", "dataset", "site", "region", "role", "expected_genet", "sample_depth_x"])
        w.writerows([
            ("A1", "PRJ1", "clones", "Angso", "Baltic", "clonal", "CloneA", "80"),
            ("A2", "PRJ1", "clones", "Angso", "Baltic", "clonal", "CloneA", "60"),
            ("A3", "PRJ1", "clones", "Angso", "Baltic", "clonal", "CloneA", "40"),
            ("B1", "PRJ2", "clones", "Bodega", "NE Pacific", "clonal", "CloneB", "50"),
            ("B2", "PRJ2", "clones", "Bodega", "NE Pacific", "clonal", "CloneB", "70"),
            ("U1", "PRJ2", "pop", "Bodega", "NE Pacific", "population", "", "30"),
            ("U2", "PRJ2", "pop", "Bodega", "NE Pacific", "population", "", "30"),
            ("POOL1", "PRJNA891275", "canada_atlantic", "MASI", "NW Atlantic", "pool", "", "120"),
        ])

    qc = tmp_path / "alignment_qc.tsv"
    qc.write_text(
        "sample_id\tnuclear_depth_q20\tflags\n"
        "A1\t78.0\tlow_mapping\n"
        "A2\t55.0\t\n"
        "A3\t39.0\t\n"
        "B1\t48.0\t\n"
        "B2\t62.0\t\n"
        "U1\t28.0\t\n"
        "U2\t29.0\t\n",
        encoding="utf-8",
    )

    rng = np.random.default_rng(11)
    n_sites = 600
    base_a = rng.integers(0, 3, size=n_sites)
    base_b = rng.integers(0, 3, size=n_sites)
    base_u1 = rng.integers(0, 3, size=n_sites)
    base_u2 = rng.integers(0, 3, size=n_sites)
    base_pool = rng.integers(0, 3, size=n_sites)

    def jitter(arr: np.ndarray, rate: float = 0.02) -> np.ndarray:
        out = arr.copy()
        flip = rng.random(n_sites) < rate
        # Only 1-step (het/hom) sequencing noise, no opposite homozygotes.
        out[flip] = np.where(out[flip] == 1, 0, 1)
        return out

    mat = np.column_stack([
        base_a, jitter(base_a, 0.02), jitter(base_a, 0.02),
        base_b, jitter(base_b, 0.01),
        base_u1, base_u2, base_pool,
    ])
    records = [
        ("chr1", i + 1, "A", "G", "PASS", "GT:DP:GQ", [_fmt_gt(int(v)) for v in mat[i]])
        for i in range(n_sites)
    ]
    vcf = _write_vcf(tmp_path / "cohort.vcf.gz", ["A1", "A2", "A3", "B1", "B2", "U1", "U2", "POOL1"], records)

    monkeypatch.setenv("ZOSTERA_REPO", str(repo))
    out_dir = tmp_path / "genets_out"
    res = CliRunner().invoke(main, [
        "genets", "--vcf", str(vcf), "--out-dir", str(out_dir), "--qc", str(qc),
    ])
    assert res.exit_code == 0, res.output
    assert "skipped 1 pool sample(s): POOL1" in res.output

    g_rows = list(csv.DictReader((out_dir / "genets.tsv").open(), delimiter="\t"))
    assert len(g_rows) == 7
    by = {r["sample_id"]: r for r in g_rows}
    assert by["A1"]["genet_id"] == by["A2"]["genet_id"] == by["A3"]["genet_id"]
    assert by["A2"]["is_representative"] == "yes"
    assert by["B1"]["genet_id"] == by["B2"]["genet_id"]
    assert by["B2"]["is_representative"] == "yes"
    assert len({by["A1"]["genet_id"], by["B1"]["genet_id"], by["U1"]["genet_id"], by["U2"]["genet_id"]}) == 4

    with gzip.open(out_dir / "pairwise_ibs.tsv.gz", "rt", encoding="utf-8") as fh:
        p_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert list(p_rows[0]) == genets.PAIR_COLUMNS
    assert sum(r["same_genet"] == "yes" for r in p_rows) == 4  # 3 pairs in CloneA + 1 in CloneB

    summary = json.loads((out_dir / "genets_summary.json").read_text())
    assert summary["genets"] == 4
    assert summary["clonal_genets"] == 2
    assert summary["singleton_genets"] == 2
    assert summary["skipped_pools"] == ["POOL1"]
    assert not summary["expected_genets_split"]
    assert not summary["expected_genets_merged"]
