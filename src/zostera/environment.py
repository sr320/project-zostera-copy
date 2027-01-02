"""Build metadata/site_environment.tsv from Bio-ORACLE v3.0 ERDDAP layers.

For every located (dataset, site) in metadata/samples.tsv, queries four
surface baseline layers (time slice 2010-01-01T00:00:00Z, 0.05 deg grid) and
snaps land-masked coastal coordinates to the nearest valid marine cell using
an expanding bounding box (SNAP_RADII_DEG). Coordinates shared across sites
are queried only once.

Outputs:
- ``metadata/site_environment.tsv``: one row per located (dataset, site)
- ``metadata/site_environment_provenance.json``: ERDDAP source, datasets, date, and missing-cell count
"""
from __future__ import annotations

import csv
import datetime
import json
import math
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from zostera.mirror import _YES
from zostera.net import get_text
from zostera.samplesheet import SampleSheetError, sample_table

ENV_TABLE = Path("metadata") / "site_environment.tsv"
ENV_PROV = Path("metadata") / "site_environment_provenance.json"
ERDDAP_BASE = "https://erddap.bio-oracle.org/erddap/griddap"
TIME_SLICE = "2010-01-01T00:00:00Z"
SNAP_RADII_DEG = (0.15, 0.40, 0.80)

LAYERS: dict[str, tuple[str, dict[str, str]]] = {
    "sst": (
        "thetao_baseline_2000_2019_depthsurf",
        {
            "thetao_mean": "sst_mean_c",
            "thetao_min": "sst_min_c",
            "thetao_max": "sst_max_c",
            "thetao_range": "sst_range_c",
        },
    ),
    "salinity": (
        "so_baseline_2000_2019_depthsurf",
        {
            "so_mean": "salinity_mean_psu",
            "so_min": "salinity_min_psu",
            "so_max": "salinity_max_psu",
            "so_range": "salinity_range_psu",
        },
    ),
    "par": (
        "par_mean_baseline_2000_2020_depthsurf",
        {
            "par_mean_mean": "par_mean",
            "par_mean_min": "par_min",
            "par_mean_max": "par_max",
            "par_mean_range": "par_range",
        },
    ),
    "kdpar": (
        "kdpar_mean_baseline_2000_2020_depthsurf",
        {
            "kdpar_mean_mean": "kdpar_mean",
            "kdpar_mean_max": "kdpar_max",
        },
    ),
}

NUMERIC_COLUMNS = [
    col
    for _, var_map in LAYERS.values()
    for col in (*var_map.values(),)
] + [f"{layer}_snap_km" for layer in LAYERS]

COLUMNS = [
    "dataset", "site", "site_name", "country", "region", "role", "n_plants",
    "lat", "lon",
    "sst_mean_c", "sst_min_c", "sst_max_c", "sst_range_c", "sst_snap_km",
    "salinity_mean_psu", "salinity_min_psu", "salinity_max_psu", "salinity_range_psu", "salinity_snap_km",
    "par_mean", "par_min", "par_max", "par_range", "par_snap_km",
    "kdpar_mean", "kdpar_max", "kdpar_snap_km",
]


class EnvironmentError(RuntimeError):
    """Could not build or validate metadata/site_environment.tsv."""


def haversine_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    """Great-circle distance in kilometers between two WGS84 points."""
    r = 6371.0088
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * r * math.asin(min(1.0, math.sqrt(a)))


def unique_sites(repo: Path) -> list[dict]:
    """One record per located (dataset, site) in metadata/samples.tsv, averaged over unique plants."""
    try:
        rows = sample_table(repo)
    except SampleSheetError as exc:
        raise EnvironmentError(str(exc)) from None

    grouped: dict[tuple[str, str], dict] = {}
    for r in rows:
        if (r.get("include") or "").strip().lower() not in _YES:
            continue
        lat_s, lon_s = (r.get("lat") or "").strip(), (r.get("lon") or "").strip()
        if not lat_s or not lon_s:
            continue
        key = (r["dataset"], r["site"])
        g = grouped.setdefault(key, {
            "dataset": r["dataset"],
            "site": r["site"],
            "site_name": r.get("site_name", ""),
            "country": r.get("country", ""),
            "region": r.get("region", ""),
            "role": r.get("role", ""),
            "plants": {},
        })
        sid = r["sample_id"]
        if sid not in g["plants"]:
            g["plants"][sid] = (float(lat_s), float(lon_s))

    out = []
    for key in sorted(grouped):
        g = grouped[key]
        coords = list(g["plants"].values())
        out.append({
            "dataset": g["dataset"],
            "site": g["site"],
            "site_name": g["site_name"],
            "country": g["country"],
            "region": g["region"],
            "role": g["role"],
            "n_plants": len(coords),
            "lat": round(sum(c[0] for c in coords) / len(coords), 5),
            "lon": round(sum(c[1] for c in coords) / len(coords), 5),
        })
    return out


def griddap_url(
    dataset_id: str,
    var_names: list[str],
    lat: float,
    lon: float,
    radius_deg: float,
    time_slice: str = TIME_SLICE,
) -> str:
    """Build a Bio-ORACLE ERDDAP griddap CSV URL for a bounding box around (lat, lon)."""
    lat_lo = max(-89.975, lat - radius_deg)
    lat_hi = min(89.975, lat + radius_deg)
    lon_lo = max(-179.975, lon - radius_deg)
    lon_hi = min(179.975, lon + radius_deg)
    clauses = ",".join(
        f"{v}[({time_slice})][({lat_lo:.4f}):({lat_hi:.4f})][({lon_lo:.4f}):({lon_hi:.4f})]"
        for v in var_names
    )
    return f"{ERDDAP_BASE}/{dataset_id}.csv?{clauses}"


def parse_griddap_csv(text: str, var_names: list[str]) -> list[tuple[float, float, dict[str, float]]]:
    """Parse ERDDAP griddap CSV (skipping units row and any row with NaN/missing values)."""
    lines = [line for line in text.splitlines() if line.strip()]
    if len(lines) < 3:
        return []
    header = next(csv.reader([lines[0]]))
    try:
        lat_i = header.index("latitude")
        lon_i = header.index("longitude")
        var_idx = {v: header.index(v) for v in var_names}
    except ValueError as exc:
        raise EnvironmentError(f"ERDDAP CSV missing expected column: {exc}") from None

    out: list[tuple[float, float, dict[str, float]]] = []
    for row in csv.reader(lines[2:]):
        if len(row) <= max(lat_i, lon_i, *var_idx.values()):
            continue
        try:
            glat = float(row[lat_i])
            glon = float(row[lon_i])
            vals: dict[str, float] = {}
            ok = True
            for v, idx in var_idx.items():
                raw = row[idx].strip()
                if not raw or raw.lower() == "nan":
                    ok = False
                    break
                fv = float(raw)
                if not math.isfinite(fv):
                    ok = False
                    break
                vals[v] = fv
            if ok:
                out.append((glat, glon, vals))
        except ValueError:
            continue
    return out


def query_point_layer(
    lat: float,
    lon: float,
    dataset_id: str,
    var_map: dict[str, str],
    *,
    get: Callable[[str], str] = get_text,
    radii: tuple[float, ...] = SNAP_RADII_DEG,
) -> tuple[dict[str, float | None], float | None]:
    """Return nearest valid marine cell values and snap distance (km) for one Bio-ORACLE layer."""
    var_names = list(var_map)
    for radius in radii:
        url = griddap_url(dataset_id, var_names, lat, lon, radius)
        cells = parse_griddap_csv(get(url), var_names)
        if cells:
            glat, glon, vals = min(cells, key=lambda c: haversine_km(lat, lon, c[0], c[1]))
            dist = haversine_km(lat, lon, glat, glon)
            return {out_col: round(vals[v], 4) for v, out_col in var_map.items()}, round(dist, 2)
    return {out_col: None for out_col in var_map.values()}, None


def fetch_all(
    repo: Path,
    *,
    jobs: int = 6,
    get: Callable[[str], str] = get_text,
    log: Callable[[str], None] = lambda m: None,
) -> tuple[list[dict], dict]:
    """Query Bio-ORACLE for every located site in metadata/samples.tsv, deduplicating coordinates."""
    sites = unique_sites(repo)
    coord_keys = sorted({(round(s["lat"], 4), round(s["lon"], 4)) for s in sites})
    log(f"Querying Bio-ORACLE v3.0 for {len(sites)} site(s) ({len(coord_keys)} unique coordinate(s))")

    def one_coord(coord: tuple[float, float]) -> tuple[tuple[float, float], dict]:
        lat, lon = coord
        vals: dict[str, str] = {}
        for layer, (ds_id, var_map) in LAYERS.items():
            got, snap_km = query_point_layer(lat, lon, ds_id, var_map, get=get)
            for col, v in got.items():
                vals[col] = "" if v is None else f"{v:.4f}"
            vals[f"{layer}_snap_km"] = "" if snap_km is None else f"{snap_km:.2f}"
        return coord, vals

    with ThreadPoolExecutor(max_workers=max(1, jobs)) as pool:
        by_coord = dict(pool.map(one_coord, coord_keys))

    rows: list[dict] = []
    missing_cells = 0
    for s in sites:
        ck = (round(s["lat"], 4), round(s["lon"], 4))
        env = by_coord[ck]
        missing_cells += sum(1 for col in NUMERIC_COLUMNS if env[col] == "")
        rows.append({
            **s,
            "lat": f"{s['lat']:.5f}",
            "lon": f"{s['lon']:.5f}",
            **env,
        })

    prov = {
        "source": "Bio-ORACLE v3.0 (Assis et al. 2024)",
        "erddap_base": ERDDAP_BASE,
        "time_slice": TIME_SLICE,
        "snap_radii_deg": list(SNAP_RADII_DEG),
        "datasets": {layer: {"dataset_id": ds_id, "variables": var_map}
                     for layer, (ds_id, var_map) in LAYERS.items()},
        "fetched_on": datetime.date.today().isoformat(),
        "sites": len(rows),
        "unique_coords": len(coord_keys),
        "missing_cells": missing_cells,
    }
    return rows, prov


def write_table(rows: list[dict], path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return path


def write_provenance(prov: dict, path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8")
    return path


def check_table(repo: Path) -> list[str]:
    """Offline validation of metadata/site_environment.tsv against metadata/samples.tsv."""
    repo = Path(repo)
    table_path = repo / ENV_TABLE
    if not table_path.exists():
        return [f"{ENV_TABLE} is missing; run `zostera environment --fetch`"]

    with table_path.open(newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames != COLUMNS:
            return [f"{ENV_TABLE} header does not match expected columns"]
        rows = list(reader)

    problems: list[str] = []
    have = {(r["dataset"], r["site"]) for r in rows}
    want = {(s["dataset"], s["site"]) for s in unique_sites(repo)}
    missing = sorted(want - have)
    if missing:
        problems.append(f"{len(missing)} site(s) missing from {ENV_TABLE}: {missing[:5]}")
    extra = sorted(have - want)
    if extra:
        problems.append(f"{len(extra)} unexpected site(s) in {ENV_TABLE}: {extra[:5]}")

    for r in rows:
        for col in ("lat", "lon", *NUMERIC_COLUMNS):
            val = (r.get(col) or "").strip()
            if val == "":
                if col in ("lat", "lon"):
                    problems.append(f"{r['dataset']}/{r['site']}: empty {col}")
                continue
            try:
                fv = float(val)
            except ValueError:
                problems.append(f"{r['dataset']}/{r['site']}: non-numeric {col}={val!r}")
                continue
            if not math.isfinite(fv):
                problems.append(f"{r['dataset']}/{r['site']}: non-finite {col}={val!r}")
    return problems
