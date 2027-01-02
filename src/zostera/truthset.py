"""Write the sample sheet workflows/truthset reads: one row per query assembly.

Assemblies come from data/reference/genome_assemblies.yaml. The default
reference (Zmarina_668_v3.1) is skipped, and assemblies whose data_policy
indicates a reservation or first-publication window (e.g. laZosMari18_p1.1 and
laZosMari18_a1.1) are skipped unless include_reserved=True.
"""
from __future__ import annotations

import csv
from pathlib import Path

from zostera.reference import load_assemblies

COLUMNS = ["assembly_id", "species", "level", "preset", "fasta"]


class TruthsetError(RuntimeError):
    """The assembly registry cannot produce a valid truthset sample sheet."""


def default_preset(species: str) -> str:
    """minimap2 preset: asm5 within Zostera marina, asm10 for other species/hybrids."""
    return "asm5" if (species or "").strip() == "Zostera marina" else "asm10"


def is_reserved(record: dict) -> bool:
    """True if data_policy indicates a reservation or first-publication window."""
    policy = (record.get("data_policy") or "").lower()
    return "reserved" in policy or "first-publication window" in policy


def build(
    repo: Path,
    *,
    reference_dir: Path | None = None,
    source: str | None = None,
    assemblies: list[str] | None = None,
    include_reserved: bool = False,
    check_exists: bool = True,
) -> tuple[list[dict], list[str]]:
    """Build workflows/truthset sample sheet rows and human-readable notes."""
    repo = Path(repo)
    records = load_assemblies(repo)
    by_id = {r["assembly_id"]: r for r in records}

    want_ids = list(assemblies or [])
    if want_ids:
        unknown = [a for a in want_ids if a not in by_id]
        if unknown:
            raise TruthsetError(f"unknown assembly id(s) in registry: {', '.join(unknown)}")
        candidates = [by_id[a] for a in want_ids]
    else:
        candidates = records

    ref_dir = Path(reference_dir) if reference_dir else repo / "data" / "reference"
    rows: list[dict] = []
    notes: list[str] = []
    skipped_reserved: list[str] = []
    missing_fasta: list[str] = []

    for rec in candidates:
        aid = rec["assembly_id"]
        if rec.get("default"):
            continue
        if source and rec.get("source") != source:
            continue
        if is_reserved(rec) and not include_reserved:
            skipped_reserved.append(aid)
            continue
        fasta = ref_dir / aid / "genomic.fna"
        if check_exists and not fasta.exists():
            missing_fasta.append(aid)
            continue
        species = rec.get("species", "")
        rows.append({
            "assembly_id": aid,
            "species": species,
            "level": rec.get("level", "contig"),
            "preset": default_preset(species),
            "fasta": str(fasta),
        })

    if skipped_reserved:
        notes.append(
            f"{len(skipped_reserved)} reserved assembl(y/ies) skipped "
            f"({', '.join(skipped_reserved)}); pass --include-reserved to include"
        )
    if missing_fasta:
        notes.append(
            f"{len(missing_fasta)} assembl(y/ies) not fetched under {ref_dir} yet "
            f"({', '.join(missing_fasta[:5])}): run `zostera fetch-reference --assembly <ID>`"
        )
    return rows, notes


def write(rows: list[dict], path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return path
