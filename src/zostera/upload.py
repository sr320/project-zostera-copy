"""Make a klone batch's results safe to copy onto gannet (docs/workflows.md, "Results to gannet").

Two files on gannet cover more than one batch, and `zostera qc` / `zostera
copynumber` on klone write them from the batch's plants alone, so a plain
upload would replace them:

* ``qc/alignment_qc.<ASM>.tsv`` holds every plant on gannet. Gannet's rows are
  added to klone's; a plant in both keeps klone's row (it was just redone).
* ``copynumber/<BIOPROJECT>/<BIOPROJECT>.<ASM>.cn_qc.tsv`` and the gene x plant
  matrices hold every plant of the study. For each study in the batch, the
  per-plant files the cohort is built from (``<sample>.<ASM>.cn_qc.json`` and
  the gene tables) are fetched from gannet for the plants klone lacks, and the
  cohort files are rewritten over all of them.

Everything is read from gannet over HTTPS, which klone's nodes reach; nothing
on gannet is changed. The upload is a plain rsync afterwards (no --delete), so
per-plant files fetched here go back unchanged.
"""
from __future__ import annotations

import csv
import io
import urllib.error
from collections.abc import Callable
from pathlib import Path

from zostera.copynumber import TIERS, Params, sample_outputs, write_cohort

Fetch = Callable[[str], bytes]


class UploadError(Exception):
    pass


def _maybe(fetch: Fetch, url: str) -> bytes | None:
    """The body of `url`, or None when gannet has no such file."""
    try:
        return fetch(url)
    except urllib.error.HTTPError as exc:
        if exc.code == 404:
            return None
        raise


def _tsv(data: bytes) -> tuple[list[str], list[dict]]:
    rd = csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t")
    rows = list(rd)
    return list(rd.fieldnames or []), rows


def merge_qc(path: Path, gannet: bytes | None) -> tuple[int, int, int]:
    """Add gannet's rows to the QC table at `path`, klone's row winning. (klone, gannet, merged) counts."""
    with path.open(newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        hdr, local = list(rd.fieldnames or []), list(rd)
    if gannet is None:
        return len(local), 0, len(local)
    ghdr, remote = _tsv(gannet)
    if ghdr != hdr:
        raise UploadError(f"{path}: columns differ from gannet's table; rerun `zostera qc` with this version "
                          f"over every plant before uploading")
    have = {r["sample_id"] for r in local}
    rows = sorted(local + [r for r in remote if r["sample_id"] not in have], key=lambda r: r["sample_id"])
    tmp = path.with_suffix(".part")
    with tmp.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=hdr, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)
    return len(local), len(remote), len(rows)


def merge_cohort(out_dir: Path, bioproject: str, asm: str, root: str, fetch: Fetch,
                 p: Params | None = None) -> tuple[list[str], list[str]]:
    """Fetch gannet's plants of one study that klone lacks, then rewrite its cohort files.

    Returns (plants fetched from gannet, plants now in the cohort).
    """
    p = p or Params()
    local = sorted(d.name for d in out_dir.iterdir()
                   if d.is_dir() and sample_outputs(out_dir, d.name, asm, p)["qc"].exists())
    base = f"{root}/copynumber/{bioproject}"
    listing = _maybe(fetch, f"{base}/{bioproject}.{asm}.cn_qc.tsv")
    remote = sorted({r["sample"] for r in _tsv(listing)[1]}) if listing else []
    fetched = []
    for s in remote:
        if s in local:
            continue
        outs = sample_outputs(out_dir, s, asm, p)
        keys = ["qc"] + [f"genes_q{t}" for t in TIERS]
        got = {}
        for k in keys:
            data = _maybe(fetch, f"{base}/{s}/{outs[k].name}")
            if data is None:
                raise UploadError(f"{bioproject}: gannet's cohort lists {s} but has no {outs[k].name}")
            got[k] = data
        outs["dir"].mkdir(parents=True, exist_ok=True)
        for k, data in got.items():
            outs[k].write_bytes(data)
        fetched.append(s)
    cohort = sorted(set(local) | set(fetched))
    if not cohort:
        raise UploadError(f"{out_dir}: no plant with copy number")
    write_cohort(out_dir, bioproject, asm, cohort, p)
    return fetched, cohort


def prepare(results: Path, asm: str, root: str, fetch: Fetch, *, log: Callable[[str], None] = print) -> None:
    """Merge the QC table and every study's cohort files under `results` with gannet's."""
    root = root.rstrip("/")
    qc_path = results / "qc" / f"alignment_qc.{asm}.tsv"
    if qc_path.exists():
        n_local, n_remote, n = merge_qc(qc_path, _maybe(fetch, f"{root}/qc/{qc_path.name}"))
        log(f"qc: {n_local} on klone + {n_remote} on gannet -> {n} plants in {qc_path.name}")
    else:
        log(f"qc: no {qc_path} (run `zostera qc` first)")
    cn = results / "copynumber"
    for d in sorted(cn.iterdir()) if cn.is_dir() else []:
        if not d.is_dir():
            continue
        fetched, cohort = merge_cohort(d, d.name, asm, root, fetch)
        log(f"copynumber/{d.name}: {len(fetched)} plant(s) fetched from gannet, {len(cohort)} in the cohort files")
