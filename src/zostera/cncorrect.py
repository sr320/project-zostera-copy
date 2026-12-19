"""Noise-scaled correction of gene copy number for noisy libraries (docs/copynumber.md, "Library noise").

Some studies' libraries add gene-specific noise that GC correction does not
remove: in Atlantic Canada (PRJNA891275) the noisier a plant, the further its
genes stray from the range-wide pattern, always in the same direction per gene.
How noisy a plant is is measured by `busco_cn_mad` (q20), the spread of its BUSCO
single-copy genes. This module estimates, for every gene, how its copy number
changes with that noise across the study's plants, and removes that much from
each plant in proportion to how far its noise is above what the study's
cleaner libraries reach (the lower quartile of its fit plants' noise).

Model, per gene g and plant p, on log2 copy number relative to the reference
median (the median over the reference plants, JGI's range-wide set):

    d[g, p] = a[g] + s[g] * noise[p]

`s[g]` is fitted by least squares over the study's other fit plants (leave this
plant out, so a plant's own biology does not set its correction), and

    corrected cn[g, p] = cn[g, p] * 2 ** (-s[g] * (noise[p] - noise0))

where `noise0` is the lower quartile of the fit plants' `busco_cn_mad`: the
noise the study's better libraries reach. The reference plants are not used for
it, because their noise mostly reflects their lower depth. Plants at or below
`noise0` are left unchanged, and so are genes whose reference median is below
`min_ref_cn` (absent or nearly so: their log ratio is unstable) or which have a
missing value in a fit plant or the reference. Fit plants are the study's plants
from its main region (the one most of them come from), so a plant from another
coast in the same study is corrected but does not shape the correction.

What this cannot tell apart: a real difference in a gene that happens to be
larger in noisier plants. With the noise score unrelated to geography that is
unlikely, but the corrected file is kept beside the raw one, never in its place.
"""
from __future__ import annotations

import csv
import gzip
import io
import math
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import numpy as np

SUMMARY_COLUMNS = ["sample", "region", "fit_plant", "busco_cn_mad", "noise_excess", "corrected",
                   "genes_corrected", "sc_frac_cn_1.5_2.5_raw", "sc_frac_cn_1.5_2.5_corrected",
                   "sc_dev_mad_raw", "sc_dev_mad_corrected"]


class CorrectionError(RuntimeError):
    pass


@dataclass(frozen=True)
class CorrectParams:
    tier: int = 20
    min_fit_plants: int = 8        # fit plants other than the one being corrected
    min_ref_cn: float = 0.5        # genes with a lower reference median are not corrected
    floor: float = 0.05            # copy number floor before taking log2


@dataclass
class Matrix:
    """A gene x plant copy number matrix as `zostera copynumber` writes it (NaN for NA)."""
    genes: list[str]
    samples: list[str]
    cn: np.ndarray                 # genes x samples


def read_matrix(text: str) -> Matrix:
    rows = list(csv.reader(io.StringIO(text), delimiter="\t"))
    if not rows or rows[0][0] != "gene_id":
        raise CorrectionError("not a gene x plant copy number matrix (no gene_id header)")
    samples = rows[0][1:]

    def num(x: str) -> float:
        try:
            return float(x)
        except ValueError:
            return math.nan

    body = [r for r in rows[1:] if r]
    if any(len(r) != len(samples) + 1 for r in body):
        raise CorrectionError("ragged copy number matrix")
    cn = np.array([[num(x) for x in r[1:]] for r in body], dtype=float).reshape(len(body), len(samples))
    return Matrix([r[0] for r in body], samples, cn)


def write_matrix(path: Path, m: Matrix) -> None:
    tmp = path.with_name(path.name + ".part")
    with gzip.open(tmp, "wt") as fh:
        fh.write("gene_id\t" + "\t".join(m.samples) + "\n")
        for gid, row in zip(m.genes, m.cn, strict=True):
            fh.write(gid + "\t" + "\t".join("NA" if math.isnan(v) else f"{v:.3f}" for v in row) + "\n")
    tmp.replace(path)


def combine(parts: list[Matrix]) -> Matrix:
    """Columns of several matrices with the same genes, side by side."""
    if not parts:
        raise CorrectionError("no reference matrices")
    genes = parts[0].genes
    for m in parts[1:]:
        if m.genes != genes:
            raise CorrectionError("reference matrices list different genes")
    return Matrix(genes, [s for m in parts for s in m.samples], np.hstack([m.cn for m in parts]))


def main_region(regions: dict[str, str], samples: list[str]) -> str:
    counts = Counter(regions.get(s, "") for s in samples)
    counts.pop("", None)
    if not counts:
        raise CorrectionError("no plant of the study has a region in metadata/samples.tsv")
    return counts.most_common(1)[0][0]


def _mad(x: np.ndarray) -> float:
    return float(np.median(np.abs(x - np.median(x)))) if x.size else math.nan


def correct(study: Matrix, noise: dict[str, float], fit: list[str], ref_median: np.ndarray, noise0: float,
            p: CorrectParams | None = None) -> tuple[Matrix, list[dict]]:
    """The study's matrix with noisy plants corrected, and one summary row per plant."""
    p = p or CorrectParams()
    if len(ref_median) != len(study.genes):
        raise CorrectionError("reference and study list different numbers of genes")
    missing = [s for s in study.samples if s not in noise or math.isnan(noise[s])]
    if missing:
        raise CorrectionError(f"no busco_cn_mad for: {', '.join(missing)}")
    idx = {s: i for i, s in enumerate(study.samples)}
    fit_idx = [idx[s] for s in fit]
    lg = np.log2(np.maximum(study.cn, p.floor))
    lref = np.log2(np.maximum(ref_median, p.floor))
    dev = lg - lref[:, None]
    usable = (ref_median >= p.min_ref_cn) & np.isfinite(ref_median) & np.isfinite(dev[:, fit_idx]).all(axis=1)
    single = usable & (ref_median >= 1.5) & (ref_median <= 2.5)
    out = study.cn.copy()
    rows = []
    for s in study.samples:
        j = idx[s]
        excess = noise[s] - noise0
        n_corr = 0
        if excess > 0:
            others = [k for k in fit_idx if k != j]
            z = np.array([noise[study.samples[k]] for k in others])
            if len(others) < p.min_fit_plants:
                raise CorrectionError(f"{s}: {len(others)} fit plants besides it, need {p.min_fit_plants}")
            zc = z - z.mean()
            if float(zc @ zc) == 0:
                raise CorrectionError(f"{s}: the fit plants' busco_cn_mad does not vary")
            y = dev[usable][:, others]
            slope = (y - y.mean(axis=1, keepdims=True)) @ zc / float(zc @ zc)
            ok = np.isfinite(study.cn[usable, j])
            col = out[usable, j]
            col[ok] = study.cn[usable, j][ok] * np.exp2(-slope[ok] * excess)
            out[usable, j] = col
            n_corr = int(ok.sum())
        d_raw = dev[single, j]
        d_cor = np.log2(np.maximum(out[single, j], p.floor)) - lref[single]
        in_raw = study.cn[single, j]
        in_cor = out[single, j]
        rows.append({
            "sample": s, "fit_plant": "yes" if j in fit_idx else "no",
            "busco_cn_mad": round(noise[s], 4), "noise_excess": round(max(excess, 0.0), 4),
            "corrected": "yes" if n_corr else "no", "genes_corrected": n_corr,
            "sc_frac_cn_1.5_2.5_raw": round(float(np.mean((in_raw >= 1.5) & (in_raw <= 2.5))), 4),
            "sc_frac_cn_1.5_2.5_corrected": round(float(np.mean((in_cor >= 1.5) & (in_cor <= 2.5))), 4),
            "sc_dev_mad_raw": round(_mad(d_raw[np.isfinite(d_raw)]), 4),
            "sc_dev_mad_corrected": round(_mad(d_cor[np.isfinite(d_cor)]), 4),
        })
    return Matrix(study.genes, study.samples, out), rows


def reference_benchmark(ref: Matrix, ref_median: np.ndarray, p: CorrectParams | None = None) -> dict:
    """Median over reference plants of the summary's single-copy measures, for comparison."""
    p = p or CorrectParams()
    single = (ref_median >= 1.5) & (ref_median <= 2.5) & np.isfinite(ref_median)
    lref = np.log2(np.maximum(ref_median[single], p.floor))
    fr, md = [], []
    for j in range(len(ref.samples)):
        x = ref.cn[single, j]
        x = x[np.isfinite(x)]
        if not x.size:
            continue
        fr.append(float(np.mean((x >= 1.5) & (x <= 2.5))))
        d = np.log2(np.maximum(ref.cn[single, j], p.floor)) - lref
        md.append(_mad(d[np.isfinite(d)]))
    return {"sc_frac_cn_1.5_2.5": round(float(np.median(fr)), 4), "sc_dev_mad": round(float(np.median(md)), 4)}


def write_summary(path: Path, rows: list[dict], regions: dict[str, str], noise0: float, n_ref: int,
                  bench: dict) -> None:
    tmp = path.with_name(path.name + ".part")
    with tmp.open("w", newline="") as fh:
        fh.write(f"# noise0 (lower quartile of fit plants' busco_cn_mad): {noise0:.4f}\n")
        fh.write(f"# reference: {n_ref} plants; their median sc_frac_cn_1.5_2.5 {bench['sc_frac_cn_1.5_2.5']}, "
                 f"sc_dev_mad {bench['sc_dev_mad']}\n")
        w = csv.DictWriter(fh, fieldnames=SUMMARY_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({**r, "region": regions.get(r["sample"], "")})
    tmp.replace(path)


def output_paths(out_dir: Path, bioproject: str, asm: str, tier: int = 20) -> dict[str, Path]:
    return {"matrix": out_dir / f"{bioproject}.{asm}.genes.q{tier}.cn.corrected.tsv.gz",
            "summary": out_dir / f"{bioproject}.{asm}.cn_correction.tsv"}


def noise_by_sample(cn_qc_text: str, tier: int = 20) -> dict[str, float]:
    out = {}
    for r in csv.DictReader(io.StringIO(cn_qc_text), delimiter="\t"):
        if r.get("tier") == f"q{tier}":
            try:
                out[r["sample"]] = float(r["busco_cn_mad"])
            except (KeyError, ValueError):
                out[r["sample"]] = math.nan
    return out


# ---------------------------------------------------------------- driver

CONFIG = Path("data") / "cn_correction.yaml"


def load_config(repo: Path) -> dict:
    import yaml

    path = Path(repo) / CONFIG
    if not path.exists():
        raise CorrectionError(f"{path} missing")
    cfg = yaml.safe_load(path.read_text()) or {}
    if not cfg.get("reference_dataset") or not isinstance(cfg.get("studies"), dict):
        raise CorrectionError(f"{path}: needs reference_dataset and studies")
    return cfg


def read_samples(repo: Path) -> list[dict]:
    with (Path(repo) / "metadata" / "samples.tsv").open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _gunzip(data: bytes) -> str:
    return (gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data).decode("utf-8")


def run(results: Path, bioproject: str, asm: str, repo: Path, root: str, fetch, *, from_gannet: bool = False,
        jobs: int = 8, p: CorrectParams | None = None, log=print) -> dict:
    """Correct one study's gene copy number; write the corrected matrix and summary beside the raw one.

    The study's cohort files are read from <results>/copynumber/<BP>/ (fetched there
    from gannet first with `from_gannet`); the reference plants' files from gannet.
    """
    import urllib.error
    from concurrent.futures import ThreadPoolExecutor

    p = p or CorrectParams()
    cfg = load_config(repo)
    if bioproject not in cfg["studies"]:
        raise CorrectionError(f"{bioproject} is not listed under studies in {CONFIG}")
    rows = [r for r in read_samples(repo) if r.get("include") == "yes"]
    regions = {r["sample_id"]: r.get("region", "") for r in rows}
    ref_plants = {r["sample_id"]: r["bioproject"] for r in rows if r.get("dataset") == cfg["reference_dataset"]}
    if not ref_plants:
        raise CorrectionError(f"no included plant of dataset {cfg['reference_dataset']} in metadata/samples.tsv")
    root = root.rstrip("/")
    out_dir = results / "copynumber" / bioproject
    names = {"matrix": f"{bioproject}.{asm}.genes.q{p.tier}.cn.tsv.gz", "qc": f"{bioproject}.{asm}.cn_qc.tsv"}
    if from_gannet:
        out_dir.mkdir(parents=True, exist_ok=True)
        for n in names.values():
            (out_dir / n).write_bytes(fetch(f"{root}/copynumber/{bioproject}/{n}"))
    for n in names.values():
        if not (out_dir / n).exists():
            raise CorrectionError(f"{out_dir / n} missing (run zostera copynumber, or pass --from-gannet)")
    study = read_matrix(_gunzip((out_dir / names["matrix"]).read_bytes()))
    noise = noise_by_sample((out_dir / names["qc"]).read_text(), p.tier)

    def one(bp: str):
        base = f"{root}/copynumber/{bp}/{bp}.{asm}"
        try:
            m = read_matrix(_gunzip(fetch(f"{base}.genes.q{p.tier}.cn.tsv.gz")))
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return None
            raise
        keep = [i for i, s in enumerate(m.samples) if s in ref_plants]
        return Matrix(m.genes, [m.samples[i] for i in keep], m.cn[:, keep])

    with ThreadPoolExecutor(max_workers=max(1, jobs)) as pool:
        got = [g for g in pool.map(one, sorted(set(ref_plants.values()))) if g is not None and g.samples]
    ref = combine(got)
    if ref.genes != study.genes:
        raise CorrectionError("the reference plants and the study list different genes")
    if len(ref.samples) < 20:
        raise CorrectionError(f"only {len(ref.samples)} reference plants on gannet, need 20")
    ref_median = np.nanmedian(ref.cn, axis=1)
    region = main_region(regions, study.samples)
    fit = [s for s in study.samples if regions.get(s) == region]
    fit_noise = [noise[s] for s in fit if s in noise and not math.isnan(noise[s])]
    if len(fit_noise) <= p.min_fit_plants:
        raise CorrectionError(f"{bioproject}: {len(fit_noise)} plants from {region}, need more than {p.min_fit_plants}")
    noise0 = float(np.percentile(fit_noise, 25))
    bench = reference_benchmark(ref, ref_median, p)
    log(f"{bioproject}: {len(study.samples)} plants, {len(fit)} from {region} fit the correction, "
        f"noise0 {noise0:.4f}; reference {len(ref.samples)} plants: single-copy genes within 1.5-2.5 "
        f"{bench['sc_frac_cn_1.5_2.5']:.1%}, deviation MAD {bench['sc_dev_mad']}")
    corrected, summary = correct(study, noise, fit, ref_median, noise0, p)
    for r in summary:
        r["region"] = regions.get(r["sample"], "")
    paths = output_paths(out_dir, bioproject, asm, p.tier)
    write_matrix(paths["matrix"], corrected)
    write_summary(paths["summary"], summary, regions, noise0, len(ref.samples), bench)
    return {"summary": summary, "noise0": noise0, "region": region, "n_ref": len(ref.samples), "benchmark": bench,
            "written": [str(paths["matrix"]), str(paths["summary"])]}
