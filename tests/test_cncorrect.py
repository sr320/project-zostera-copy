"""Offline tests for `zostera cn-correct` (src/zostera/cncorrect.py) on simulated gene copy number."""
from __future__ import annotations

import gzip
import io
import math
import urllib.error
from pathlib import Path

import numpy as np
import pytest

from zostera.cncorrect import (
    CorrectionError,
    CorrectParams,
    Matrix,
    correct,
    output_paths,
    read_matrix,
    run,
    write_matrix,
)

N_GENES = 2000
ABSENT = 5          # genes 0-4: reference median ~0 (absent), never corrected
DUP_GENE, DUP_PLANT = 10, "S11"   # a real duplication in one noisy plant


def _simulate(seed: int = 3):
    rng = np.random.default_rng(seed)
    tech = rng.normal(0, 1.5, N_GENES)                       # per-gene response to library noise
    ref_cn = np.full(N_GENES, 2.0)
    ref_cn[:ABSENT] = 0.02
    reference = ref_cn[:, None] * np.exp2(rng.normal(0, 0.08, (N_GENES, 30)))
    samples = [f"S{i:02d}" for i in range(1, 13)] + ["OTHER"]
    noise = dict(zip(samples, [0.05, 0.05, 0.055, 0.06, 0.07, 0.08, 0.1, 0.12, 0.15, 0.2, 0.25, 0.3, 0.25], strict=True))
    truth = ref_cn[:, None] * np.exp2(rng.normal(0, 0.05, (N_GENES, len(samples))))
    truth[DUP_GENE, samples.index(DUP_PLANT)] = 4.0
    study = truth * np.exp2(tech[:, None] * (np.array([noise[s] for s in samples]) - 0.05))
    regions = {s: "NW Atlantic" for s in samples[:-1]} | {"OTHER": "NE Pacific"}
    genes = [f"g{i:05d}" for i in range(N_GENES)]
    return genes, samples, noise, regions, Matrix(genes, samples, study), truth, Matrix(
        genes, [f"R{i:02d}" for i in range(30)], reference)


def _dev(cn, truth):
    return np.log2(np.maximum(cn, 0.05)) - np.log2(np.maximum(truth, 0.05))


def test_correct_removes_noise_and_keeps_biology():
    genes, samples, noise, regions, study, truth, ref = _simulate()
    fit = [s for s in samples if regions[s] == "NW Atlantic"]
    noise0 = float(np.percentile([noise[s] for s in fit], 25))
    out, rows = correct(study, noise, fit, np.median(ref.cn, axis=1), noise0)
    by = {r["sample"]: r for r in rows}
    k = samples.index("S12")
    present = slice(ABSENT, None)
    before = np.median(np.abs(_dev(study.cn[present, k], truth[present, k])))
    after = np.median(np.abs(_dev(out.cn[present, k], truth[present, k])))
    assert before > 0.2 and after < 0.06
    assert by["S12"]["sc_frac_cn_1.5_2.5_corrected"] > 0.97 > by["S12"]["sc_frac_cn_1.5_2.5_raw"]
    # plants at or below noise0 are untouched, to the bit
    for s in ("S01", "S02", "S03"):
        assert by[s]["corrected"] == "no"
        np.testing.assert_array_equal(out.cn[:, samples.index(s)], study.cn[:, samples.index(s)])
    # the real duplication survives in a noisy plant
    j = samples.index(DUP_PLANT)
    assert by[DUP_PLANT]["corrected"] == "yes"
    assert 3.6 < out.cn[DUP_GENE, j] < 4.4
    # absent genes are left as they are
    np.testing.assert_array_equal(out.cn[:ABSENT], study.cn[:ABSENT])
    # a plant from another region is corrected but did not fit the correction
    assert by["OTHER"]["fit_plant"] == "no" and by["OTHER"]["corrected"] == "yes"
    assert by["S12"]["fit_plant"] == "yes"


def test_correct_leaves_out_the_plant_itself():
    """A plant's own unique deviation must not be fitted away: the slope is from the other plants."""
    genes, samples, noise, regions, study, truth, ref = _simulate(5)
    fit = samples[:-1]
    noise0 = 0.05
    out, _ = correct(study, noise, fit, np.median(ref.cn, axis=1), noise0)
    j = samples.index("S12")
    bumped = study.cn.copy()
    bumped[100:120, j] *= 1.6                                # plant-specific gain at 20 genes
    out2, _ = correct(Matrix(genes, samples, bumped), noise, fit, np.median(ref.cn, axis=1), noise0)
    ratio = out2.cn[100:120, j] / out.cn[100:120, j]
    np.testing.assert_allclose(ratio, 1.6, rtol=1e-9)


def test_correct_errors():
    genes, samples, noise, regions, study, truth, ref = _simulate()
    refm = np.median(ref.cn, axis=1)
    with pytest.raises(CorrectionError, match="fit plants"):
        correct(study, noise, samples[:5], refm, 0.05)
    with pytest.raises(CorrectionError, match="no busco_cn_mad"):
        correct(study, {k: v for k, v in noise.items() if k != "S05"}, samples[:-1], refm, 0.05)
    with pytest.raises(CorrectionError, match="does not vary"):
        correct(study, dict.fromkeys(samples, 0.1) | {"S12": 0.3}, samples[:-1], refm, 0.05)
    with pytest.raises(CorrectionError, match="different numbers"):
        correct(study, noise, samples[:-1], refm[:-1], 0.05)


def test_matrix_roundtrip_keeps_na(tmp_path: Path):
    m = read_matrix("gene_id\tA\tB\ng1\t2.000\tNA\ng2\t0.5\t3\n")
    assert math.isnan(m.cn[0, 1]) and m.cn[1, 1] == 3
    p = tmp_path / "x.tsv.gz"
    write_matrix(p, m)
    with gzip.open(p, "rt") as fh:
        text = fh.read()
    assert text == "gene_id\tA\tB\ng1\t2.000\tNA\ng2\t0.500\t3.000\n"
    with pytest.raises(CorrectionError, match="gene_id"):
        read_matrix("gene\tA\n")


def _matrix_text(m: Matrix) -> str:
    buf = io.StringIO()
    buf.write("gene_id\t" + "\t".join(m.samples) + "\n")
    for g, row in zip(m.genes, m.cn, strict=True):
        buf.write(g + "\t" + "\t".join(f"{v:.4f}" for v in row) + "\n")
    return buf.getvalue()


def test_run_with_fake_gannet(tmp_path: Path):
    genes, samples, noise, regions, study, truth, ref = _simulate()
    asm, bp, root = "Zm_TEST", "PRJSTUDY", "https://example.org/zc"
    repo = tmp_path / "repo"
    (repo / "data").mkdir(parents=True)
    (repo / "metadata").mkdir()
    (repo / "data" / "cn_correction.yaml").write_text(
        "reference_dataset: refset\nstudies:\n  PRJSTUDY:\n    note: test\n")
    lines = ["sample_id\tbioproject\tdataset\tregion\tinclude"]
    lines += [f"{s}\t{bp}\tstudyset\t{regions[s]}\tyes" for s in samples]
    ref_bps = {}
    for i, s in enumerate(ref.samples):
        ref_bps[s] = f"PRJREF{i % 3}"                          # three reference studies
        lines.append(f"{s}\t{ref_bps[s]}\trefset\tNE Pacific\tyes")
    lines.append("X99\tPRJREF9\trefset\tNE Pacific\tyes")     # not on gannet: 404, skipped
    (repo / "metadata" / "samples.tsv").write_text("\n".join(lines) + "\n")
    files = {f"{root}/copynumber/{bp}/{bp}.{asm}.genes.q20.cn.tsv.gz": gzip.compress(_matrix_text(study).encode()),
             f"{root}/copynumber/{bp}/{bp}.{asm}.cn_qc.tsv": (
                 "sample\ttier\tbusco_cn_mad\n" + "".join(f"{s}\tq0\t0.9\n{s}\tq20\t{noise[s]}\n" for s in samples)
             ).encode()}
    for k in range(3):
        cols = [i for i, s in enumerate(ref.samples) if ref_bps[s] == f"PRJREF{k}"]
        m = Matrix(genes, [ref.samples[i] for i in cols], ref.cn[:, cols])
        files[f"{root}/copynumber/PRJREF{k}/PRJREF{k}.{asm}.genes.q20.cn.tsv.gz"] = gzip.compress(
            _matrix_text(m).encode())

    def fetch(url: str) -> bytes:
        if url not in files:
            raise urllib.error.HTTPError(url, 404, "Not Found", None, None)
        return files[url]

    res = run(tmp_path / "results", bp, asm, repo, root, fetch, from_gannet=True, jobs=2, log=lambda m: None)
    assert res["n_ref"] == 30 and res["region"] == "NW Atlantic"
    paths = output_paths(tmp_path / "results" / "copynumber" / bp, bp, asm)
    with gzip.open(paths["matrix"], "rt") as fh:
        corrected = read_matrix(fh.read())
    assert corrected.samples == samples and corrected.genes == genes
    summary = paths["summary"].read_text().splitlines()
    assert summary[0].startswith("# noise0") and summary[1].startswith("# reference: 30 plants")
    assert summary[2].split("\t")[:3] == ["sample", "region", "fit_plant"]
    other = next(line for line in summary if line.startswith("OTHER\t"))
    assert other.split("\t")[1:3] == ["NE Pacific", "no"]
    with pytest.raises(CorrectionError, match="not listed"):
        run(tmp_path / "results", "PRJOTHER", asm, repo, root, fetch, log=lambda m: None)
    with pytest.raises(CorrectionError, match="missing"):
        run(tmp_path / "empty", bp, asm, repo, root, fetch, log=lambda m: None)


def test_params_defaults():
    p = CorrectParams()
    assert p.tier == 20 and p.min_ref_cn == 0.5
