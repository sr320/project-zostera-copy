"""Map curated candidate gene families (data/candidates.yaml) to Zmarina_668_v3.1 loci.

Reads Phytozome's ``Zmarina_668_v3.1.P14.annotation_info.txt.gz`` and the local
bundle's ``gene_info.tsv`` coordinates, matching PFAM accessions per family and
writing ``metadata/candidate_genes.tsv`` (docs/candidates.md).
"""
from __future__ import annotations

import csv
import gzip
import re
from collections.abc import Callable
from pathlib import Path

import yaml

from zostera.net import get_bytes

CONFIG = Path("data") / "candidates.yaml"
TABLE = Path("metadata") / "candidate_genes.tsv"
COLUMNS = [
    "gene_id", "axis", "family", "chrom", "start", "end", "strand",
    "matched_pfams", "all_pfams", "go_terms", "arabi_hit", "arabi_defline",
]
_SPLIT = re.compile(r"[,\s]+")


class CandidatesError(RuntimeError):
    """Could not build or validate metadata/candidate_genes.tsv."""


def load_config(repo: Path) -> dict:
    path = Path(repo) / CONFIG
    if not path.exists():
        raise CandidatesError(f"{CONFIG} not found")
    cfg = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    if not cfg.get("gene_families"):
        raise CandidatesError(f"{CONFIG} has no gene_families entries")
    return cfg


def _tokens(val: str) -> set[str]:
    return {t for t in _SPLIT.split((val or "").strip()) if t}


def read_text_maybe_gz(path: Path) -> str:
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.decompress(path.read_bytes()).decode("utf-8", errors="replace")
    return path.read_text(encoding="utf-8", errors="replace")


def parse_annotation_info(text: str) -> dict[str, dict]:
    """Collapse Phytozome annotation_info.txt transcripts by locusName."""
    loci: dict[str, dict] = {}
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) < 12:
            continue
        locus = cols[1].strip()
        if not locus:
            continue
        rec = loci.setdefault(locus, {
            "pfams": set(),
            "go_terms": set(),
            "arabi_hit": "",
            "arabi_defline": "",
        })
        rec["pfams"].update(_tokens(cols[4]))
        rec["go_terms"].update(_tokens(cols[9]))
        if not rec["arabi_hit"] and cols[10].strip():
            rec["arabi_hit"] = cols[10].strip()
        if not rec["arabi_defline"] and cols[11].strip():
            rec["arabi_defline"] = cols[11].strip()
    return loci


def read_gene_coords(path: Path) -> dict[str, dict]:
    """Read gene coordinates from a reference bundle's gene_info.tsv."""
    path = Path(path)
    if not path.exists():
        raise CandidatesError(f"{path} not found; run `zostera fetch-reference` first")
    with path.open(newline="", encoding="utf-8") as fh:
        return {r["gene_id"]: r for r in csv.DictReader(fh, delimiter="\t") if r.get("gene_id")}


def build_rows(cfg: dict, annotations: dict[str, dict], coords: dict[str, dict]) -> list[dict]:
    """Match loci to every configured family by PFAM intersection."""
    rows: list[dict] = []
    for fam in cfg["gene_families"]:
        axis = fam["axis"]
        family = fam["family"]
        want_pfams = set(fam["pfams"])
        for gene_id, ann in annotations.items():
            hit = sorted(ann["pfams"] & want_pfams)
            if not hit:
                continue
            c = coords.get(gene_id)
            if c is None:
                continue
            rows.append({
                "gene_id": gene_id,
                "axis": axis,
                "family": family,
                "chrom": c["chrom"],
                "start": c["start"],
                "end": c["end"],
                "strand": c.get("strand", ""),
                "matched_pfams": ",".join(hit),
                "all_pfams": ",".join(sorted(ann["pfams"])),
                "go_terms": " ".join(sorted(ann["go_terms"])),
                "arabi_hit": ann["arabi_hit"],
                "arabi_defline": ann["arabi_defline"],
            })
    rows.sort(key=lambda r: (r["axis"], r["family"], r["chrom"], int(r["start"]), r["gene_id"]))
    return rows


def fetch_annotation_file(
    repo: Path,
    dest: Path,
    *,
    force: bool = False,
    get_bytes_fn: Callable[[str], bytes] = get_bytes,
) -> Path:
    """Download Phytozome annotation_info.txt.gz if absent (or force=True)."""
    dest = Path(dest)
    if dest.exists() and not force:
        return dest
    cfg = load_config(repo)
    url = cfg["annotation_source"]["url"]
    dest.parent.mkdir(parents=True, exist_ok=True)
    data = get_bytes_fn(url)
    tmp = dest.with_suffix(dest.suffix + ".part")
    tmp.write_bytes(data)
    tmp.replace(dest)
    return dest


def write_table(rows: list[dict], path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return path


def check_table(repo: Path) -> list[str]:
    """Offline validation of metadata/candidate_genes.tsv against data/candidates.yaml."""
    repo = Path(repo)
    cfg = load_config(repo)
    path = repo / TABLE
    if not path.exists():
        return [f"{TABLE} is missing; run `zostera candidates --fetch`"]

    with path.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames != COLUMNS:
            return [f"{TABLE} header does not match expected columns"]
        rows = list(reader)

    problems: list[str] = []
    seen_families = {r["family"] for r in rows}
    for fam in cfg["gene_families"]:
        if fam["family"] not in seen_families:
            problems.append(f"family {fam['family']!r} has 0 genes in {TABLE}")

    for r in rows:
        gid = r.get("gene_id", "")
        if not gid.startswith("Zosma"):
            problems.append(f"unexpected gene_id {gid!r}")
        if not r.get("chrom"):
            problems.append(f"{gid}: empty chrom")
        try:
            s, e = int(r["start"]), int(r["end"])
            if s >= e:
                problems.append(f"{gid}: start {s} >= end {e}")
        except ValueError:
            problems.append(f"{gid}: non-integer coordinates ({r.get('start')!r}, {r.get('end')!r})")
    return problems
