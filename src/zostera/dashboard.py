"""Build site/data.json, the data behind the GitHub Pages dashboard (site/index.html).

Adapted from project-herring-copy's dashboard (VENDORED_FROM_HERRING.md). Nothing
on the page is typed in; it is assembled from:

* data/mirror_projects.yaml                the BioProjects in scope, in mirror order
* data/phases.yaml                         where each phase of PLAN.md stands
* metadata/ena-runs-*.tsv                  the committed ENA inventory: species, sample,
                                           country and coordinates of every run
* ENA's read-run report (live)             FASTQ files and bytes each project will need
* raw/<ACCESSION>/mirror_manifest.tsv      what is mirrored on gannet (data_host.yaml url_base)
* qc/alignment_qc.<ASM>.tsv and            per plant aligned so far: alignment QC and the
  copynumber/<BP>/<BP>.<ASM>.cn_qc.tsv     copy number fit, both on gannet

Changes from herring: three taxa instead of two herring species; the 201
single-plant BioProjects of JGI's range-wide panel are rolled into one row, with
a row per site under it; and herring's sampling-through-time chart is replaced
by sites by latitude on each coastline, since the questions here are spatial
(PLAN.md section 1).

The Pages workflow (.github/workflows/pages.yml) runs `zostera build-dashboard`
on every push to main and every few hours, so mirror progress shows up without
a commit.
"""
from __future__ import annotations

import csv
import json
import re
import subprocess
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import yaml

from zostera.mirror import ena_md5, load_mirror_config

INVENTORY_GLOB = "ena-runs-*.tsv"
SPECIES = {"Zostera marina": "Z. marina",
           "Zostera pacifica": "Z. pacifica",
           "Zostera marina x Zostera pacifica": "hybrid"}

# JGI's range-wide panel: one BioProject per plant, titled "Zostera marina <ID> Resequencing".
PANEL_TITLE = re.compile(r"^Zostera marina \S+ Resequencing$")
PANEL_ID = "JGI panel"
PANEL_NOTE = "JGI range-wide panel: one BioProject per plant, 16 locations on four coastlines"

# Coastlines by longitude (PLAN.md 3.8, replicated gradients). Order is the chart's.
COASTS = [("NE Pacific", -180, -100), ("NW Atlantic", -100, -30),
          ("NE Atlantic, Baltic, Mediterranean", -30, 60), ("NW Pacific", 100, 180)]
# Order of the results table. metadata/samples.tsv names regions more finely than COASTS does.
REGIONS = ["NE Pacific", "NW Atlantic", "NE Atlantic", "Baltic", "Mediterranean", "NW Pacific"]
SITE_ROUND = 1   # decimals of a degree: plants within ~10 km count as one site


def load_phases(repo: Path) -> list[dict]:
    path = Path(repo) / "data" / "phases.yaml"
    return (yaml.safe_load(path.read_text()) or {}).get("phases", []) if path.exists() else []


def load_inventory(repo: Path) -> list[dict]:
    """Every run in the newest committed inventory of each name (files sort by date)."""
    newest: dict[str, Path] = {}
    for p in sorted((Path(repo) / "metadata").glob(INVENTORY_GLOB)):
        newest[p.name.rsplit("-", 3)[0]] = p
    rows = []
    for p in newest.values():
        with p.open(newline="") as fh:
            rows += list(csv.DictReader(fh, delimiter="\t"))
    return rows


def _in_scope(row: dict, cfg: dict) -> bool:
    return (row.get("library_strategy") in cfg["library_strategies"]
            and row.get("instrument_platform") in cfg["platforms"]
            and row.get("library_source") in cfg["library_sources"]
            and row.get("scientific_name") in SPECIES)


def scoped_runs(rows: list[dict], cfg: dict) -> list[dict]:
    accs = {p["accession"] for p in cfg["projects"]}
    return [r for r in rows if r.get("study_accession") in accs and _in_scope(r, cfg)]


def _country(row: dict) -> str:
    return re.split(r"\s*:\s*", row.get("country") or "")[0].strip()


def _place(row: dict) -> str:
    """'USA: California, Sonoma County, Bodega Harbor' -> 'Bodega Harbor, USA'; 'Norway' -> 'Norway'."""
    raw = (row.get("country") or "").strip()
    if ":" not in raw:
        return raw
    country, rest = (s.strip() for s in raw.split(":", 1))
    return f"{rest.split(',')[-1].strip()}, {country}" if rest else country


def _coords(row: dict) -> tuple[float, float] | None:
    try:
        return float(row["lat"]), float(row["lon"])
    except (KeyError, TypeError, ValueError):
        return None


def coast(lon: float) -> str | None:
    return next((name for name, lo, hi in COASTS if lo <= lon < hi), None)


def panel_accessions(rows: list[dict], cfg: dict) -> set[str]:
    """The configured BioProjects that belong to JGI's range-wide panel, by ENA study title."""
    accs = {p["accession"] for p in cfg["projects"]}
    return {r["study_accession"] for r in rows
            if r.get("study_accession") in accs and PANEL_TITLE.match(r.get("study_title") or "")}


def _empty() -> dict:
    return {"species": Counter(), "countries": Counter(), "samples": set(), "runs": 0, "bases": 0}


def _add(p: dict, r: dict) -> None:
    p["species"][SPECIES[r["scientific_name"]]] += 1
    if c := _country(r):
        p["countries"][c] += 1
    if r.get("sample_accession"):
        p["samples"].add(r["sample_accession"])
    p["runs"] += 1
    p["bases"] += int(r.get("base_count") or 0)


def project_inventory(runs: list[dict]) -> dict[str, dict]:
    """Per BioProject: runs per taxon, countries, plants (BioSamples), bases. In-scope runs only."""
    out: dict[str, dict] = {}
    for r in runs:
        _add(out.setdefault(r["study_accession"], _empty()), r)
    return out


def sites_by_coast(runs: list[dict]) -> dict:
    """Plants (BioSamples) per site, sites placed on a coastline by longitude.

    A site is the coordinates rounded to SITE_ROUND decimals. Runs without
    coordinates are counted, not placed.
    """
    sites: dict[tuple, dict] = {}
    unplaced: set[str] = set()
    for r in runs:
        xy = _coords(r)
        sample = r.get("sample_accession") or r["run_accession"]
        if xy is None or coast(xy[1]) is None:
            unplaced.add(sample)
            continue
        key = (round(xy[0], SITE_ROUND), round(xy[1], SITE_ROUND))
        s = sites.setdefault(key, {"lat": key[0], "lon": key[1], "coast": coast(xy[1]),
                                   "places": Counter(), "samples": set(), "projects": set()})
        s["places"][_place(r)] += 1
        s["samples"].add(sample)
        s["projects"].add(r["study_accession"])
    placed = {smp for s in sites.values() for smp in s["samples"]}
    out = []
    for s in sorted(sites.values(), key=lambda s: (s["coast"], s["lat"])):
        out.append({"lat": s["lat"], "lon": s["lon"], "coast": s["coast"],
                    "place": s["places"].most_common(1)[0][0] or f"{s['lat']}, {s['lon']}",
                    "plants": len(s["samples"]), "projects": len(s["projects"])})
    return {"coasts": [c for c, _, _ in COASTS], "sites": out,
            "unplaced": len(unplaced - placed)}


def mirror_summary(files: list[dict] | None, ledger: dict[str, dict] | None) -> dict | None:
    """What of a project's wanted files is on gannet against ENA's current MD5. None if unknown."""
    if ledger is None:
        return None
    if files is None:
        rows = list(ledger.values())
    else:
        rows = [ledger[f["file"]] for f in files
                if f["file"] in ledger and ena_md5(ledger[f["file"]]) == f["md5"]]
    sources = Counter(r.get("source") or "" for r in rows)
    # The same files at ENA's sizes: gannet's copies are compressed differently, so only
    # this can be compared with gb_planned.
    have = {r["file"] for r in rows}
    planned = [f for f in files or [] if f["file"] in have]
    return {"files": len(rows),
            "gb_of_planned": round(sum(int(f["bytes"] or 0) for f in planned) / 1e9, 1),
            "gb": round(sum(int(r.get("bytes") or 0) for r in rows) / 1e9, 1),
            "runs": len({r.get("run_accession") for r in rows}),
            "from_ncbi": sources.get("ncbi_sra", 0),
            "from_ena": len(rows) - sources.get("ncbi_sra", 0),
            "last_mirrored": max((r.get("mirrored_on") or "" for r in rows), default="")}


def _combine_mirror(parts: list[dict | None]) -> dict | None:
    if any(m is None for m in parts):
        return None
    return {"files": sum(m["files"] for m in parts),
            "gb_of_planned": round(sum(m["gb_of_planned"] for m in parts), 1),
            "gb": round(sum(m["gb"] for m in parts), 1),
            "runs": sum(m["runs"] for m in parts),
            "from_ncbi": sum(m["from_ncbi"] for m in parts),
            "from_ena": sum(m["from_ena"] for m in parts),
            "last_mirrored": max((m["last_mirrored"] for m in parts), default="")}


def _state(files_planned: int | None, m: dict | None) -> str:
    if files_planned and m is not None and m["files"] >= files_planned:
        return "complete"
    if m and m["files"]:
        return "mirroring"
    return "waiting"


def _row(acc: str, note: str, inv: dict, files: list[dict] | None, m: dict | None,
         url: str, mirror_url: str | None) -> dict:
    files_planned = len(files) if files is not None else None
    return {
        "accession": acc, "note": note,
        "species": dict(inv["species"]),
        "runs": inv["runs"],
        "plants": len(inv["samples"]),
        "gbases": round(inv["bases"] / 1e9),
        "countries": [c for c, _ in inv["countries"].most_common()],
        "files_planned": files_planned,
        "gb_planned": round(sum(int(f["bytes"] or 0) for f in files) / 1e9, 1) if files is not None else None,
        "mirror": m, "state": _state(files_planned, m),
        "url": url, "mirror_url": mirror_url,
    }


RESULT_TIER = "q20"   # copy number tier shown: MAPQ >= 20, the one `zostera copynumber` reports


def _num(v: str | None, scale: float = 1.0, digits: int = 2) -> float | None:
    try:
        return round(float(v) * scale, digits)
    except (TypeError, ValueError):
        return None


def results_summary(qc_rows: list[dict] | None, cn_rows: list[dict] | None,
                    qc_url: str | None = None) -> dict | None:
    """Per plant, its alignment QC (gannet's qc/alignment_qc table) and copy number fit
    (the RESULT_TIER rows of each BioProject's cn_qc table). None if gannet's QC table
    could not be read; a plant without a fit has None in the copy number fields."""
    if qc_rows is None:
        return None
    cn = {r["sample"]: r for r in (cn_rows or []) if r.get("tier") == RESULT_TIER}
    plants = []
    for r in qc_rows:
        c = cn.get(r["sample_id"], {})
        plants.append({
            "sample_id": r["sample_id"], "bioproject": r.get("bioproject", ""),
            "site": r.get("site", ""), "site_name": r.get("site_name", ""),
            "country": r.get("country", ""), "region": r.get("region", ""),
            "nuclear_depth": _num(r.get("nuclear_depth_q0"), digits=1),
            "mapped_pct": _num(r.get("mapped_pct"), digits=1),
            "duplication_pct": _num(r.get("duplication_pct"), digits=1),
            "downsampled_to": r.get("downsampled_to") or "",
            "flags": [f for f in (r.get("flags") or "").split(";") if f],
            "genome_median_cn": _num(c.get("genome_median_cn"), digits=3),
            "genome_cn_mad": _num(c.get("genome_cn_mad"), digits=3),
            "busco_pct": _num(c.get("busco_frac_cn_1.5_2.5"), 100, 1),
        })
    plants.sort(key=lambda p: (REGIONS.index(p["region"]) if p["region"] in REGIONS else len(REGIONS),
                               p["region"], p["site"], p["sample_id"]))
    return {"tier": RESULT_TIER, "qc_url": qc_url, "plants": plants,
            "flagged": sum(bool(p["flags"]) for p in plants),
            "with_cn": sum(p["genome_median_cn"] is not None for p in plants)}


def _git(repo: Path, *args: str) -> str:
    proc = subprocess.run(["git", *args], cwd=repo, capture_output=True, text=True)
    return proc.stdout.strip() if proc.returncode == 0 else ""


def build(repo: Path, *, wanted: dict[str, list[dict] | None], ledgers: dict[str, dict] | None,
          repo_url: str, url_base: str | None, now: datetime | None = None,
          results: dict | None = None) -> dict:
    """The dashboard's data.

    `wanted`: per accession, the files the mirror wants (from ENA), or None if ENA
    could not be read. `ledgers`: per accession, the gannet ledger ({} when there is
    none yet); None for the whole dict when gannet could not be read. `results`:
    results_summary() of gannet's QC and copy number tables, None if not read.
    """
    repo = Path(repo)
    cfg = load_mirror_config(repo)
    rows = load_inventory(repo)
    runs = scoped_runs(rows, cfg)
    inv = project_inventory(runs)
    panel = panel_accessions(rows, cfg)
    base = url_base.rstrip("/") if url_base else None

    def one(acc: str, note: str) -> dict:
        files = wanted.get(acc)
        m = mirror_summary(files, (ledgers or {}).get(acc)) if ledgers is not None else None
        return _row(acc, note, inv.get(acc) or _empty(), files, m,
                    f"https://www.ebi.ac.uk/ena/browser/view/{acc}",
                    f"{base}/raw/{acc}/" if base else None)

    projects: list[dict] = []
    members: list[dict] = []
    for p in cfg["projects"]:
        acc = p["accession"]
        if acc in panel:
            if not members:
                projects.append({"accession": PANEL_ID})   # placeholder: the panel's place in mirror order
            members.append(one(acc, str(p.get("note", ""))))
        else:
            projects.append(one(acc, p.get("note", "")))

    if members:
        projects[next(i for i, x in enumerate(projects) if x["accession"] == PANEL_ID)] = \
            panel_row(members, inv, runs, panel, wanted, base)

    if results:
        aligned = Counter(p["bioproject"] for p in results["plants"])
        for x in projects:
            for row in [x, *x.get("sites", [])]:
                row["aligned"] = sum(aligned[a] for a in row.get("members", [row["accession"]]))
    for x in projects:
        for row in [x, *x.get("sites", [])]:
            row.pop("members", None)

    phases = load_phases(repo)
    known = [x for x in projects if x["gb_planned"] is not None]
    totals = {
        "projects": len(cfg["projects"]),
        "rows": len(projects),
        "runs": len(runs),
        "plants": len({r.get("sample_accession") for r in runs}),
        "runs_by_species": dict(Counter(SPECIES[r["scientific_name"]] for r in runs)),
        "gb_planned": round(sum(x["gb_planned"] for x in known), 1),
        "planned_complete": len(known) == len(projects),
        "files_planned": sum(x["files_planned"] or 0 for x in projects),
        "mirrored_gb": round(sum((x["mirror"] or {}).get("gb", 0) for x in projects), 1),
        "mirrored_gb_of_planned": round(sum((x["mirror"] or {}).get("gb_of_planned", 0) for x in projects), 1),
        "mirrored_files": sum((x["mirror"] or {}).get("files", 0) for x in projects),
        "projects_complete": sum(x["state"] == "complete" for x in projects if x["accession"] != PANEL_ID)
        + sum(m["state"] == "complete" for m in members),
        "countries": len({_country(r) for r in runs} - {""}),
        "phases_done": sum(ph.get("status") == "done" for ph in phases),
        "plants_aligned": len(results["plants"]) if results else 0,
    }
    return {
        "generated_at": (now or datetime.now(timezone.utc)).isoformat(timespec="seconds"),
        "commit": _git(repo, "rev-parse", "--short", "HEAD"),
        "repo_url": repo_url,
        "ena_available": all(wanted.get(p["accession"]) is not None for p in cfg["projects"]),
        "mirror_available": ledgers is not None,
        "phases": phases,
        "projects": projects,
        "space": sites_by_coast(runs),
        "results": results,
        "totals": totals,
    }


def panel_row(members: list[dict], inv: dict, runs: list[dict], panel: set[str],
              wanted: dict, base: str | None) -> dict:
    """One row for JGI's panel, with a sub-row per site.

    A site is the letters of the plant's ID (SD601 -> SD, BBMa1901 -> BBMa), named
    by ENA's country field. The European and Algerian plants all share the prefix
    ZM, so for them the location alone is the site.
    """
    by_site: dict[str, list[dict]] = {}
    place_of = {r["study_accession"]: _place(r) for r in runs if r["study_accession"] in panel}
    for m in members:
        place = place_of.get(m["accession"], "") or "no location given"
        code = (re.match(r"[A-Za-z]+", m["note"]) or [""])[0]
        by_site.setdefault(place if code in ("", "ZM") else f"{place} ({code})", []).append(m)

    def merge(ms: list[dict], acc: str, note: str) -> dict:
        i = _empty()
        for m in ms:
            src = inv.get(m["accession"]) or _empty()
            i["species"] += src["species"]
            i["countries"] += src["countries"]
            i["samples"] |= src["samples"]
            i["runs"] += src["runs"]
            i["bases"] += src["bases"]
        fl = [wanted.get(m["accession"]) for m in ms]
        files = None if any(f is None for f in fl) else [f for part in fl for f in part]
        row = _row(acc, note, i, files, _combine_mirror([m["mirror"] for m in ms]), None, None)
        row["bioprojects"] = len(ms)
        row["members"] = [m["accession"] for m in ms]
        row["complete_projects"] = sum(m["state"] == "complete" for m in ms)
        return row

    sites = [merge(ms, place, ms[0]["note"] if len(ms) == 1 else f"{ms[0]['note']}–{ms[-1]['note']}")
             for place, ms in by_site.items()]
    out = merge(members, PANEL_ID, PANEL_NOTE)
    out["sites"] = sites
    return out


def write(data: dict, out: Path) -> Path:
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(data, indent=1) + "\n")
    return out
