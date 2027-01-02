"""Clonal genet assignment from pairwise SNP identity-by-state (PLAN.md 3.5).

Eelgrass is clonal: ramets of one genet share nearly identical diploid
genotypes and are not independent samples for population analyses. This module
reads a merged multi-sample VCF/VCF.GZ of biallelic SNPs, computes pairwise
IBS, exact genotype concordance, and opposite-homozygote rate (0/0 vs 1/1)
using vectorized NumPy matrix operations, clusters ramets into genets, and
chooses one representative per genet (preferring unflagged highest-depth
plants).

Outputs under <out_dir>:
- ``genets.tsv``: one row per sample with genet_id, genet_size, and representative flag
- ``pairwise_ibs.tsv.gz``: pairwise metrics above report_min_ibs (or within-genet / all pairs)
- ``genets_summary.json``: counts, parameters, expected_genet splits/merges, and chaining warnings
"""
from __future__ import annotations

import csv
import gzip
import json
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

from zostera.callsheet import read_qc_text
from zostera.samplesheet import sample_table

GENET_COLUMNS = [
    "sample_id", "bioproject", "dataset", "site", "region", "expected_genet",
    "genet_id", "genet_size", "is_representative", "depth_x", "flags",
    "min_ibs_in_genet", "max_hom_mismatch_in_genet",
]

PAIR_COLUMNS = [
    "sample_1", "sample_2", "site_1", "site_2", "shared_sites",
    "ibs", "gt_concordance", "hom_mismatch", "same_genet",
]

_GT_MAP = {
    ("0", "0"): 0,
    ("0", "1"): 1,
    ("1", "0"): 1,
    ("1", "1"): 2,
}


class GenetError(RuntimeError):
    """The input VCF or parameters cannot produce genet assignments."""


@dataclass(frozen=True)
class GenetParams:
    min_dp: int = 5
    min_gq: int = 20
    min_call_rate: float = 0.5
    min_maf: float = 0.0
    min_shared: int = 500
    ibs_threshold: float = 0.95
    max_hom_mismatch: float = 0.02
    report_min_ibs: float = 0.85


def _open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8") if path.suffix == ".gz" else path.open("r", encoding="utf-8")


def _parse_int_field(val: str) -> int | None:
    if not val or val == ".":
        return None
    try:
        return int(val)
    except ValueError:
        return None


def _decode_gt(raw: str) -> int:
    if not raw or "." in raw:
        return -1
    sep = "/" if "/" in raw else ("|" if "|" in raw else None)
    if sep is None:
        return -1
    parts = raw.split(sep)
    if len(parts) != 2:
        return -1
    return _GT_MAP.get((parts[0], parts[1]), -1)


def read_vcf_genotypes(
    path: Path,
    *,
    min_dp: int = 5,
    min_gq: int = 20,
    exclude_samples: set[str] | None = None,
    min_call_rate: float = 0.5,
    min_maf: float = 0.0,
) -> tuple[list[str], np.ndarray, dict]:
    """Read biallelic PASS SNPs from a multi-sample VCF/VCF.GZ into int8 matrix (sites x samples)."""
    path = Path(path)
    drop = exclude_samples or set()
    samples: list[str] = []
    keep_idx: list[int] = []
    rows: list[np.ndarray] = []
    records_read = 0
    biallelic_snps = 0

    with _open_text(path) as fh:
        for line in fh:
            if not line or line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                header = line.rstrip("\n").split("\t")
                if len(header) < 10:
                    raise GenetError(f"{path}: VCF header has no sample columns")
                all_samples = header[9:]
                keep_idx = [i for i, s in enumerate(all_samples) if s not in drop]
                samples = [all_samples[i] for i in keep_idx]
                if not samples:
                    raise GenetError(f"{path}: no samples remain after exclusions")
                continue
            if not samples:
                raise GenetError(f"{path}: variant record encountered before #CHROM header")

            records_read += 1
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                continue
            ref, alt, filt, fmt = fields[3], fields[4], fields[6], fields[8]
            if filt not in ("PASS", "."):
                continue
            if len(ref) != 1 or len(alt) != 1 or ref == alt or "," in alt or alt in (".", "<*>"):
                continue
            biallelic_snps += 1

            fmt_keys = fmt.split(":")
            try:
                gt_i = fmt_keys.index("GT")
            except ValueError:
                continue
            dp_i = fmt_keys.index("DP") if "DP" in fmt_keys else None
            gq_i = fmt_keys.index("GQ") if "GQ" in fmt_keys else None

            n_samp = len(keep_idx)
            geno = np.full(n_samp, -1, dtype=np.int8)
            sample_fields = fields[9:]
            n_called = 0
            alt_sum = 0
            for out_i, src_i in enumerate(keep_idx):
                if src_i >= len(sample_fields):
                    continue
                vals = sample_fields[src_i].split(":")
                if gt_i >= len(vals):
                    continue
                g = _decode_gt(vals[gt_i])
                if g < 0:
                    continue
                if min_dp > 0 and dp_i is not None:
                    dp = _parse_int_field(vals[dp_i]) if dp_i < len(vals) else None
                    if dp is None or dp < min_dp:
                        continue
                if min_gq > 0 and gq_i is not None:
                    gq = _parse_int_field(vals[gq_i]) if gq_i < len(vals) else None
                    if gq is None or gq < min_gq:
                        continue
                geno[out_i] = g
                n_called += 1
                alt_sum += g

            if n_called == 0:
                continue
            if n_called / n_samp < min_call_rate:
                continue
            af = alt_sum / (2.0 * n_called)
            if af <= 0.0 or af >= 1.0:
                continue
            if min(af, 1.0 - af) < min_maf:
                continue
            rows.append(geno)

    if not samples:
        raise GenetError(f"{path}: missing #CHROM header")
    if not rows:
        raise GenetError(f"{path}: no biallelic SNP sites passed filters "
                         f"(records={records_read}, biallelic_snps={biallelic_snps})")

    matrix = np.vstack(rows)
    stats = {
        "records_read": records_read,
        "biallelic_snps": biallelic_snps,
        "sites_kept": int(matrix.shape[0]),
    }
    return samples, matrix, stats


def pairwise_identity(G: np.ndarray) -> dict[str, np.ndarray]:
    """Compute pairwise shared sites, IBS, exact concordance, and opposite-homozygote rate."""
    H0 = (G == 0).astype(np.float64)
    H1 = (G == 1).astype(np.float64)
    H2 = (G == 2).astype(np.float64)
    called = H0 + H1 + H2

    shared = called.T @ called
    exact = H0.T @ H0 + H1.T @ H1 + H2.T @ H2
    opp_hom = H0.T @ H2 + H2.T @ H0
    one_diff = shared - exact - opp_hom

    with np.errstate(divide="ignore", invalid="ignore"):
        ibs = np.where(shared > 0, (exact + 0.5 * one_diff) / shared, np.nan)
        gt_concordance = np.where(shared > 0, exact / shared, np.nan)
        hom_mismatch = np.where(shared > 0, opp_hom / shared, np.nan)

    return {
        "shared": shared.astype(np.int64),
        "ibs": ibs,
        "gt_concordance": gt_concordance,
        "hom_mismatch": hom_mismatch,
    }


def _float_or_none(val: str | None) -> float | None:
    if val is None:
        return None
    s = str(val).strip()
    if not s or s.upper() == "NA":
        return None
    try:
        return float(s)
    except ValueError:
        return None


def _sample_depth(sid: str, metadata: dict[str, dict], qc: dict[str, dict]) -> float:
    q = qc.get(sid, {})
    m = metadata.get(sid, {})
    d = _float_or_none(q.get("nuclear_depth_q20"))
    if d is not None:
        return d
    d = _float_or_none(m.get("sample_depth_x"))
    return d if d is not None else 0.0


def _sample_flags(sid: str, qc: dict[str, dict]) -> str:
    return (qc.get(sid, {}).get("flags") or "").strip()


def _pick_representative(members: list[str], metadata: dict[str, dict], qc: dict[str, dict]) -> str:
    return min(
        members,
        key=lambda sid: (
            bool(_sample_flags(sid, qc)),
            -_sample_depth(sid, metadata, qc),
            sid,
        ),
    )


def assign_genets(
    samples: list[str],
    pw: dict[str, np.ndarray],
    metadata: dict[str, dict],
    qc: dict[str, dict],
    p: GenetParams,
    *,
    all_pairs: bool = False,
) -> tuple[list[dict], list[dict], dict]:
    """Cluster samples into connected components meeting IBS and homozygote-mismatch thresholds."""
    n = len(samples)
    parent = list(range(n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    shared = pw["shared"]
    ibs = pw["ibs"]
    gt_conc = pw["gt_concordance"]
    hom_mm = pw["hom_mismatch"]

    for i in range(n):
        for j in range(i + 1, n):
            if (shared[i, j] >= p.min_shared
                    and not np.isnan(ibs[i, j])
                    and ibs[i, j] >= p.ibs_threshold
                    and hom_mm[i, j] <= p.max_hom_mismatch):
                union(i, j)

    comps_by_root: dict[int, list[int]] = {}
    for i in range(n):
        comps_by_root.setdefault(find(i), []).append(i)

    # Sort deterministically by representative's (region, site, sample_id).
    comp_records = []
    for idxs in comps_by_root.values():
        member_names = [samples[i] for i in idxs]
        rep = _pick_representative(member_names, metadata, qc)
        rm = metadata.get(rep, {})
        comp_records.append(((rm.get("region", ""), rm.get("site", ""), rep), idxs, rep))
    comp_records.sort(key=lambda x: x[0])

    genet_of: dict[str, str] = {}
    genet_rows: list[dict] = []
    suspicious_clusters: list[dict] = []
    cross_site_genets: list[dict] = []

    for g_num, (_, idxs, rep) in enumerate(comp_records, start=1):
        gid = f"G{g_num:04d}"
        g_size = len(idxs)
        min_ibs = None
        max_mm = None
        if g_size > 1:
            pair_ibs = [float(ibs[idxs[a], idxs[b]])
                        for a in range(g_size) for b in range(a + 1, g_size)
                        if not np.isnan(ibs[idxs[a], idxs[b]])]
            pair_mm = [float(hom_mm[idxs[a], idxs[b]])
                       for a in range(g_size) for b in range(a + 1, g_size)
                       if not np.isnan(hom_mm[idxs[a], idxs[b]])]
            min_ibs = round(min(pair_ibs), 6) if pair_ibs else None
            max_mm = round(max(pair_mm), 6) if pair_mm else None
            if g_size >= 3 and min_ibs is not None and min_ibs < p.ibs_threshold - 0.03:
                suspicious_clusters.append({
                    "genet_id": gid,
                    "size": g_size,
                    "min_ibs": min_ibs,
                    "max_hom_mismatch": max_mm,
                    "samples": sorted(samples[i] for i in idxs),
                })

        sites = sorted({metadata.get(samples[i], {}).get("site", "") for i in idxs} - {""})
        if len(sites) > 1:
            cross_site_genets.append({
                "genet_id": gid,
                "sites": sites,
                "samples": sorted(samples[i] for i in idxs),
            })

        for i in idxs:
            sid = samples[i]
            genet_of[sid] = gid
            m = metadata.get(sid, {})
            depth = _sample_depth(sid, metadata, qc)
            genet_rows.append({
                "sample_id": sid,
                "bioproject": m.get("bioproject", ""),
                "dataset": m.get("dataset", ""),
                "site": m.get("site", ""),
                "region": m.get("region", ""),
                "expected_genet": m.get("expected_genet", ""),
                "genet_id": gid,
                "genet_size": g_size,
                "is_representative": "yes" if sid == rep else "no",
                "depth_x": f"{depth:.2f}" if depth else "",
                "flags": _sample_flags(sid, qc),
                "min_ibs_in_genet": "" if min_ibs is None else f"{min_ibs:.5f}",
                "max_hom_mismatch_in_genet": "" if max_mm is None else f"{max_mm:.5f}",
            })

    genet_rows.sort(key=lambda r: (r["genet_id"], r["is_representative"] != "yes", r["sample_id"]))

    # Expected-genet concordance checks.
    exp_to_genets: dict[str, set[str]] = {}
    genet_to_exps: dict[str, set[str]] = {}
    for r in genet_rows:
        eg = r["expected_genet"]
        if eg:
            exp_to_genets.setdefault(eg, set()).add(r["genet_id"])
            genet_to_exps.setdefault(r["genet_id"], set()).add(eg)
    expected_genets_split = {eg: sorted(gs) for eg, gs in sorted(exp_to_genets.items()) if len(gs) > 1}
    expected_genets_merged = {gid: sorted(egs) for gid, egs in sorted(genet_to_exps.items()) if len(egs) > 1}

    pair_rows: list[dict] = []
    for i in range(n):
        for j in range(i + 1, n):
            sh = int(shared[i, j])
            if sh <= 0:
                continue
            s1, s2 = samples[i], samples[j]
            same = genet_of[s1] == genet_of[s2]
            val_ibs = float(ibs[i, j])
            if all_pairs or same or val_ibs >= p.report_min_ibs:
                pair_rows.append({
                    "sample_1": s1,
                    "sample_2": s2,
                    "site_1": metadata.get(s1, {}).get("site", ""),
                    "site_2": metadata.get(s2, {}).get("site", ""),
                    "shared_sites": sh,
                    "ibs": f"{val_ibs:.5f}",
                    "gt_concordance": f"{float(gt_conc[i, j]):.5f}",
                    "hom_mismatch": f"{float(hom_mm[i, j]):.5f}",
                    "same_genet": "yes" if same else "no",
                })

    summary = {
        "samples": n,
        "genets": len(comp_records),
        "clonal_genets": sum(len(idxs) > 1 for _, idxs, _ in comp_records),
        "singleton_genets": sum(len(idxs) == 1 for _, idxs, _ in comp_records),
        "parameters": asdict(p),
        "suspicious_clusters": suspicious_clusters,
        "expected_genets_split": expected_genets_split,
        "expected_genets_merged": expected_genets_merged,
        "cross_site_genets": cross_site_genets,
    }
    return genet_rows, pair_rows, summary


def _load_metadata(repo: Path | None) -> dict[str, dict]:
    if repo is None:
        return {}
    meta: dict[str, dict] = {}
    for r in sample_table(repo):
        meta.setdefault(r["sample_id"], r)
    return meta


def run(
    vcf: Path,
    out_dir: Path,
    repo: Path | None = None,
    qc_path: Path | None = None,
    *,
    p: GenetParams = GenetParams(),
    include_pools: bool = False,
    all_pairs: bool = False,
) -> dict:
    """Assign genets from a multi-sample VCF and write genets.tsv, pairwise_ibs.tsv.gz, genets_summary.json."""
    metadata = _load_metadata(repo)
    qc = read_qc_text(Path(qc_path).read_text(encoding="utf-8")) if qc_path else {}

    exclude: set[str] = set()
    if not include_pools:
        exclude = {sid for sid, m in metadata.items() if (m.get("role") or "").lower() == "pool"}

    samples, G, vcf_stats = read_vcf_genotypes(
        Path(vcf),
        min_dp=p.min_dp,
        min_gq=p.min_gq,
        exclude_samples=exclude,
        min_call_rate=p.min_call_rate,
        min_maf=p.min_maf,
    )
    with _open_text(Path(vcf)) as fh:
        vcf_samples = set()
        for line in fh:
            if line.startswith("#CHROM"):
                vcf_samples = set(line.rstrip("\n").split("\t")[9:])
                break
    skipped_pools = sorted(exclude & vcf_samples)

    pw = pairwise_identity(G)
    genet_rows, pair_rows, summary = assign_genets(samples, pw, metadata, qc, p, all_pairs=all_pairs)
    summary["vcf"] = str(vcf)
    summary["vcf_stats"] = vcf_stats
    summary["skipped_pools"] = skipped_pools

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    with (out_dir / "genets.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=GENET_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(genet_rows)
    with gzip.open(out_dir / "pairwise_ibs.tsv.gz", "wt", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=PAIR_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(pair_rows)
    (out_dir / "genets_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary
