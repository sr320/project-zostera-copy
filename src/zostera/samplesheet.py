"""Write the sample sheet workflows/align reads: one row per mirrored run.

Runs and plants come from metadata/samples.tsv (docs/samples.md): only runs
marked `include`, under the plant's curated sample_id. The FASTQ files of each
run come from ENA's read-run report, and a run is kept only when every one of
its files is in the BioProject's gannet ledger with ENA's current MD5. The
ledger's own MD5 of the gannet copy goes in the sheet, and the workflow checks
each file against it before trimming, so a truncated transfer from gannet
cannot reach the aligner.

Runs of one plant share a sample_id; the workflow aligns them separately (one
read group each) and merges them before duplicate marking.

Adapted from project-herring-copy's src/herring/samplesheet.py
(VENDORED_FROM_HERRING.md): there, plants were named from ENA's sample alias;
here they come from metadata/samples.tsv, and one sheet can span BioProjects
(the JGI panel is 201 of them).
"""
from __future__ import annotations

import csv
from collections.abc import Callable
from pathlib import Path

from zostera.mirror import _YES, SAMPLE_SHEET, ena_md5, wanted_files

COLUMNS = ["sample_id", "sample_accession", "bioproject", "run_accession", "layout",
           "fastq_1", "fastq_2", "md5_1", "md5_2", "read_count"]


class SampleSheetError(RuntimeError):
    """The sample table does not list what is asked for."""


def sample_table(repo: Path) -> list[dict]:
    path = Path(repo) / SAMPLE_SHEET
    if not path.exists():
        raise SampleSheetError(f"{SAMPLE_SHEET} is missing; build it with `zostera samples`")
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def accessions_for(repo: Path, *, accessions: list[str] | None = None, dataset: str | None = None) -> list[str]:
    """BioProjects named directly, or every BioProject of a dataset, in table order."""
    table = sample_table(repo)
    known = list(dict.fromkeys(r["bioproject"] for r in table))
    if dataset:
        out = list(dict.fromkeys(r["bioproject"] for r in table if r["dataset"] == dataset))
        if not out:
            datasets = sorted({r["dataset"] for r in table})
            raise SampleSheetError(f"no dataset {dataset!r} in {SAMPLE_SHEET}; datasets: {', '.join(datasets)}")
        return out
    missing = [a for a in accessions or [] if a not in known]
    if missing:
        raise SampleSheetError(f"{missing} not in {SAMPLE_SHEET}")
    return list(accessions or [])


def build(repo: Path, accession: str, ledger: dict[str, dict], *,
          runs: list[str] | None = None, fetch_runs: Callable[[str], list[dict]] | None = None
          ) -> tuple[list[dict], list[str]]:
    """Sample sheet rows for one BioProject, and notes on runs left out."""
    table = {r["run_accession"]: r for r in sample_table(repo) if r["bioproject"] == accession}
    if not table:
        raise SampleSheetError(f"{accession} has no rows in {SAMPLE_SHEET}")
    files, notes = wanted_files(repo, accession, fetch_runs=fetch_runs)
    by_run: dict[str, list[dict]] = {}
    for f in files:
        by_run.setdefault(f["run_accession"], []).append(f)

    if runs:
        missing = sorted(set(runs) - set(by_run))
        if missing:
            notes.append(f"asked for but not included in {SAMPLE_SHEET}: {missing[:5]}")
        by_run = {k: v for k, v in by_run.items() if k in set(runs)}

    rows, not_mirrored, odd = [], [], []
    for run in sorted(by_run):
        fs = sorted(by_run[run], key=lambda f: int(f["mate"]))
        done = [ledger.get(f["file"]) for f in fs]
        if not all(d and ena_md5(d) == f["md5"] for d, f in zip(done, fs, strict=True)):
            not_mirrored.append(run)
            continue
        if len(fs) not in (1, 2):
            odd.append(run)
            continue
        t = table[run]
        rows.append({
            "sample_id": t["sample_id"], "sample_accession": t["sample_accession"], "bioproject": accession,
            "run_accession": run, "layout": "PAIRED" if len(fs) == 2 else "SINGLE",
            "fastq_1": fs[0]["file"], "fastq_2": fs[1]["file"] if len(fs) == 2 else "",
            "md5_1": done[0]["md5"], "md5_2": done[1]["md5"] if len(fs) == 2 else "",
            "read_count": _pairs(fs),
        })
    if not_mirrored:
        notes.append(f"{len(not_mirrored)} run(s) not (fully) on gannet yet: {not_mirrored[:5]}")
        # A plant is aligned once, from every run it has: aligned from some of them, it would be
        # marked done on gannet (--skip-aligned) and its other runs never added.
        partial = sorted({table[run]["sample_id"] for run in not_mirrored} & {r["sample_id"] for r in rows})
        if partial:
            rows = [r for r in rows if r["sample_id"] not in set(partial)]
            notes.append(f"{len(partial)} plant(s) left out until all their runs are on gannet: {partial[:5]}")
    if odd:
        notes.append(f"{len(odd)} run(s) with more than two FASTQ files left out: {odd[:5]}")
    return rows, notes


def _pairs(fs: list[dict]) -> str:
    """The sheet's read_count: records per FASTQ file (read pairs for a paired run), which the
    align workflow sizes its chunks from. ENA's read_count is that, except for projects listed
    under read_count_per_mate, whose read_count counts both mates of a pair."""
    rc = fs[0].get("read_count") or ""
    if rc and len(fs) == 2 and fs[0].get("read_count_per_mate"):
        return str(int(rc) // 2)
    return rc


def plants(repo: Path, accessions: list[str], runs: list[str] | None = None) -> list[dict]:
    """Plants with an included run in these BioProjects, by sample_id: {sample_id, bioproject}.

    Read from metadata/samples.tsv alone, so a batch can be chosen before ENA is asked.
    """
    accs, want = set(accessions), set(runs or [])
    seen = {(r["sample_id"], r["bioproject"]) for r in sample_table(repo)
            if r["bioproject"] in accs and (r.get("include") or "").strip().lower() in _YES
            and (not want or r["run_accession"] in want)}
    return [{"sample_id": s, "bioproject": b} for s, b in sorted(seen)]


def collect(plant_list: list[dict], build_one: Callable[[str], tuple], limit: int | None,
            map_: Callable = map) -> tuple[list[dict], dict[str, tuple]]:
    """Rows of the first `limit` plants (by sample_id) that have runs on gannet.

    `build_one(accession)` returns (accession, rows, notes) and is called only for
    the BioProjects of plants still needed, a wave at a time through `map_`, so a
    ten-plant batch from the 201-BioProject JGI panel asks ENA about ten or so
    BioProjects, not all of them. Returns the rows and each BioProject's result.
    """
    done: dict[str, tuple] = {}
    rows: list[dict] = []
    chosen: set[str] = set()
    i = 0
    while i < len(plant_list) and (limit is None or len(chosen) < limit):
        need = len(plant_list) - i if limit is None else limit - len(chosen)
        wave = plant_list[i:i + need]
        new = list(dict.fromkeys(p["bioproject"] for p in wave if p["bioproject"] not in done))
        for acc, result in zip(new, map_(build_one, new), strict=True):
            done[acc] = result
        for p in wave:
            mine = [r for r in done[p["bioproject"]][1] if r["sample_id"] == p["sample_id"]]
            if mine:
                chosen.add(p["sample_id"])
                rows += mine
        i += len(wave)
    return rows, done


def aligned_url(base: str, row: dict, assembly: str) -> str:
    """Where gannet holds a plant's full-depth CRAM (data/data_host.yaml layout)."""
    return f"{base}/alignments/{row['bioproject']}/{row['sample_id']}/{row['sample_id']}.{assembly}.cram"


def skip_aligned(rows: list[dict], exists: Callable[[str], bool], base: str, assembly: str
                 ) -> tuple[list[dict], list[str]]:
    """Rows of plants whose CRAM is not on gannet yet, and the plants left out."""
    done = sorted({r["sample_id"] for r in rows if exists(aligned_url(base, r, assembly))})
    return [r for r in rows if r["sample_id"] not in set(done)], done


def limit_samples(rows: list[dict], limit: int | None) -> list[dict]:
    """At most `limit` plants (first by sample_id), with all their runs; rows sorted."""
    rows = sorted(rows, key=lambda r: (r["sample_id"], r["run_accession"]))
    if limit is None:
        return rows
    keep = set(sorted({r["sample_id"] for r in rows})[:limit])
    return [r for r in rows if r["sample_id"] in keep]


def write(rows: list[dict], path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return path
