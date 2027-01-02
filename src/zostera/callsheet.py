"""Write the CRAM sample sheet workflows/call reads: one row per aligned plant.

Plants come from metadata/samples.tsv (docs/samples.md) and alignment details
(downsampled CRAM copies, measured nuclear depth, QC flags) come from
alignment_qc.<ASSEMBLY>.tsv (docs/qc.md). By default:

- Pooled libraries (role == "pool", e.g. PRJNA891275) are skipped because
  diploid SV/SNP calling and genet assignment are invalid on Pool-seq.
- Plants with a ds40 copy (above 60x nuclear depth in workflows/align) use the
  downsampled population CRAM so depth does not track study; pass
  --full-depth (or --downsample-target 0) to use the full-depth CRAM instead.
"""
from __future__ import annotations

import csv
import io
from collections.abc import Callable
from pathlib import Path

from zostera.mirror import _YES, SAMPLE_SHEET
from zostera.samplesheet import SampleSheetError, sample_table

COLUMNS = ["sample_id", "bioproject", "layout", "role", "nuclear_depth", "cram", "crai"]


class CallSheetError(RuntimeError):
    """The sample table or QC table cannot produce a valid call sample sheet."""


def read_qc_text(text: str) -> dict[str, dict]:
    """Parse alignment_qc.<ASM>.tsv text into {sample_id: row}."""
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    if not reader.fieldnames or "sample_id" not in reader.fieldnames:
        raise CallSheetError("QC table is missing required 'sample_id' column")
    return {r["sample_id"]: r for r in reader if r.get("sample_id")}


def sample_layout(rows: list[dict]) -> str:
    """PAIRED if any included run of the plant is paired-end, else SINGLE."""
    return "PAIRED" if any((r.get("layout") or "").strip().upper() == "PAIRED" for r in rows) else "SINGLE"


def select_plants(
    repo: Path,
    *,
    accessions: list[str] | None = None,
    datasets: list[str] | None = None,
    all_plants: bool = False,
) -> list[dict]:
    """One record per included plant from metadata/samples.tsv, sorted by sample_id."""
    try:
        table = sample_table(repo)
    except SampleSheetError as exc:
        raise CallSheetError(str(exc)) from None

    if all_plants and (accessions or datasets):
        raise CallSheetError("cannot combine --all with --accession or --dataset")
    if not all_plants and not accessions and not datasets:
        raise CallSheetError("give --accession, --dataset, or --all")

    known_bps = {r["bioproject"] for r in table}
    known_ds = {r["dataset"] for r in table}
    want_bps = set(accessions or [])
    want_ds = set(datasets or [])

    if not all_plants:
        bad_bps = sorted(want_bps - known_bps)
        if bad_bps:
            raise CallSheetError(f"{bad_bps} not in {SAMPLE_SHEET}")
        bad_ds = sorted(want_ds - known_ds)
        if bad_ds:
            raise CallSheetError(f"unknown dataset(s) {bad_ds} in {SAMPLE_SHEET}; "
                                 f"datasets: {', '.join(sorted(known_ds))}")

    by_sample: dict[str, list[dict]] = {}
    for r in table:
        if (r.get("include") or "").strip().lower() not in _YES:
            continue
        if not all_plants and r["bioproject"] not in want_bps and r["dataset"] not in want_ds:
            continue
        by_sample.setdefault(r["sample_id"], []).append(r)

    out = []
    for sid in sorted(by_sample):
        rs = by_sample[sid]
        first = rs[0]
        out.append({
            "sample_id": sid,
            "bioproject": first["bioproject"],
            "dataset": first.get("dataset", ""),
            "role": (first.get("role") or "population").strip().lower(),
            "layout": sample_layout(rs),
        })
    return out


def cram_filenames(
    sample_id: str,
    assembly: str,
    qc_row: dict,
    downsample_target: int | None,
) -> tuple[str, str]:
    """Return (cram, crai) filenames, preferring ds<N> when present in downsampled_to."""
    depths = {d.strip() for d in (qc_row.get("downsampled_to") or "").split(",") if d.strip()}
    if downsample_target and downsample_target > 0 and str(downsample_target) in depths:
        prefix = f"{sample_id}.{assembly}.ds{downsample_target}"
    else:
        prefix = f"{sample_id}.{assembly}"
    return f"{prefix}.cram", f"{prefix}.cram.crai"


def evidence_url(base: str, row: dict, assembly: str, suffix: str = "snps.g.vcf.gz") -> str:
    """Where gannet holds a plant's evidence marker file (data/data_host.yaml layout)."""
    return f"{base.rstrip('/')}/evidence/{row['bioproject']}/{row['sample_id']}/{row['sample_id']}.{assembly}.{suffix}"


def evidence_path(results: Path, row: dict, assembly: str, suffix: str = "snps.g.vcf.gz") -> Path:
    """Where a local results directory holds a plant's evidence marker file."""
    return (Path(results) / "evidence" / row["bioproject"] / row["sample_id"]
            / f"{row['sample_id']}.{assembly}.{suffix}")


def _parse_flags(qc_row: dict) -> list[str]:
    return [f.strip() for f in (qc_row.get("flags") or "").split(";") if f.strip()]


def build(
    plants: list[dict],
    qc_by_sample: dict[str, dict],
    assembly: str,
    *,
    include_pools: bool = False,
    downsample_target: int | None = 40,
    exclude_flagged: bool = False,
    exclude_flags: list[str] | None = None,
) -> tuple[list[dict], list[str]]:
    """Build workflows/call sample sheet rows and human-readable notes."""
    drop_set = {f.strip() for f in (exclude_flags or []) if f.strip()}
    rows: list[dict] = []
    notes: list[str] = []

    skipped_pools: list[str] = []
    missing_qc: list[str] = []
    skipped_flags: list[str] = []
    kept_flagged = 0
    used_ds = 0

    for p in sorted(plants, key=lambda x: x["sample_id"]):
        sid = p["sample_id"]
        role = (p.get("role") or "population").lower()
        if role == "pool" and not include_pools:
            skipped_pools.append(sid)
            continue
        qc = qc_by_sample.get(sid)
        if qc is None:
            missing_qc.append(sid)
            continue
        qc_flags = _parse_flags(qc)
        if (exclude_flagged and qc_flags) or (drop_set and drop_set.intersection(qc_flags)):
            skipped_flags.append(sid)
            continue
        if qc_flags:
            kept_flagged += 1
        cram, crai = cram_filenames(sid, assembly, qc, downsample_target)
        if downsample_target and downsample_target > 0 and f".ds{downsample_target}." in cram:
            used_ds += 1
        raw_depth = (qc.get("nuclear_depth_q0") or "").strip()
        nuclear_depth = "" if raw_depth.upper() == "NA" else raw_depth
        rows.append({
            "sample_id": sid,
            "bioproject": p["bioproject"],
            "layout": p["layout"],
            "role": role,
            "nuclear_depth": nuclear_depth,
            "cram": cram,
            "crai": crai,
        })

    if skipped_pools:
        bps = sorted({p["bioproject"] for p in plants if p["sample_id"] in set(skipped_pools)})
        notes.append(
            f"{len(skipped_pools)} pooled sample(s) left out (role=pool, e.g. {', '.join(bps[:3])}); "
            "pass --include-pools to include"
        )
    if missing_qc:
        notes.append(f"{len(missing_qc)} plant(s) not yet aligned / missing from QC table: "
                     f"{', '.join(missing_qc[:5])}")
    if skipped_flags:
        notes.append(f"{len(skipped_flags)} plant(s) excluded by QC flags: {', '.join(skipped_flags[:5])}")
    if kept_flagged:
        notes.append(f"{kept_flagged} plant(s) kept with QC flags (use --exclude-flagged to drop)")
    if used_ds:
        notes.append(f"{used_ds} plant(s) using ds{downsample_target} CRAM")
    return rows, notes


def skip_called(rows: list[dict], exists: Callable[[dict], bool]) -> tuple[list[dict], list[str]]:
    """Drop rows whose evidence output already exists; return (kept_rows, skipped_sample_ids)."""
    kept: list[dict] = []
    skipped: list[str] = []
    for r in rows:
        if exists(r):
            skipped.append(r["sample_id"])
        else:
            kept.append(r)
    return kept, sorted(skipped)


def write(rows: list[dict], path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return path
