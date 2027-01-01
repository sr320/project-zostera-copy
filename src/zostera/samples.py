"""Build metadata/samples.tsv: one row per mirrored run, with what is known of the plant it came from.

Three inputs, all in the repository so the table can be rebuilt offline:

- metadata/ena-runs-*.tsv: ENA's run tables, filtered exactly as the mirror
  filters them (data/mirror_projects.yaml), so the table lists the runs the
  mirror takes and no others.
- metadata/biosample-attributes-<date>.tsv: every attribute of every BioSample
  behind those runs, as registered (`zostera samples --fetch` writes it).
- The per-study rules below, which turn each submitter's own naming into a
  site, a tidal position or an expected genet. Where a rule is a reading of
  sample names and not a registered attribute, the row's `notes` says so.

`zostera mirror-fastq` reads run_accession, bioproject and include from the
table: once a project has rows, exactly the runs marked `yes` are mirrored.
"""
from __future__ import annotations

import csv
import io
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections.abc import Callable
from pathlib import Path

from zostera.mirror import load_mirror_config
from zostera.net import get_text

SAMPLES = Path("metadata") / "samples.tsv"
GENOME_BP = 260_500_000   # Zmarina_668_v3.1; depth columns are nominal (bases / this)
MIN_RUN_BASES = 1_000_000   # a run registered with fewer bases holds no usable reads

# Runs that are not short-insert resequencing, with the reason; kept in the table
# but marked include = no. ENA's library records for the v1 reference clone
# (PRJNA41721) give these a nominal insert of 4,000 bp: mate-pair libraries made
# for the assembly. 8692's only run aligned with 2.2 kb inserts, 66 % duplicates
# and 2.7x nuclear depth (klone batch 7, 2026-12-11).
UNUSABLE_RUNS = {
    "SRR351324": "mate-pair library (ENA nominal insert 4,000 bp)",
    "SRR394067": "mate-pair library (ENA nominal insert 4,000 bp)",
    "SRR394068": "mate-pair library (ENA nominal insert 4,000 bp)",
}

COLUMNS = [
    "sample_id", "sample_accession", "bioproject", "run_accession", "dataset", "role",
    "species", "tax_id", "sample_alias", "site", "site_name", "source_group", "country",
    "region", "lat", "lon", "collection_date", "tidal_position", "expected_genet", "genet_id",
    "library_strategy", "layout", "instrument_model", "base_count", "run_depth_x",
    "sample_depth_x", "include", "exclude_reason", "notes",
]

NCBI_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
ENA_SAMPLE_XML = "https://www.ebi.ac.uk/ena/browser/api/xml/"
_MISSING = {"", "missing", "not applicable", "not provided", "not collected", "na", "n/a"}
_UNSAFE = re.compile(r"[^A-Za-z0-9._-]+")


class SamplesError(RuntimeError):
    """The inputs do not agree, or a BioSample record could not be fetched."""


# --- BioSample records -----------------------------------------------------------

def parse_ncbi_biosamples(xml_text: str) -> dict[str, dict[str, str]]:
    """accession -> {field: value} from an NCBI BioSampleSet document."""
    out: dict[str, dict[str, str]] = {}
    for bs in ET.fromstring(xml_text).iter("BioSample"):
        rec = {"title": (bs.findtext("Description/Title") or "").strip(),
               "owner": (bs.findtext("Owner/Name") or "").strip()}
        for i in bs.iter("Id"):
            if i.get("db_label") == "Sample name":
                rec["sample_name"] = (i.text or "").strip()
        for a in bs.iter("Attribute"):
            rec[a.get("harmonized_name") or a.get("attribute_name")] = (a.text or "").strip()
        out[bs.get("accession")] = rec
    return out


def parse_ena_sample(xml_text: str) -> dict[str, dict[str, str]]:
    """accession -> {field: value} from an ENA SAMPLE_SET document."""
    out: dict[str, dict[str, str]] = {}
    for s in ET.fromstring(xml_text).iter("SAMPLE"):
        rec = {"title": (s.findtext("TITLE") or "").strip(),
               "description": (s.findtext("DESCRIPTION") or "").strip(),
               "owner": s.get("center_name") or "", "sample_name": s.get("alias") or ""}
        for a in s.iter("SAMPLE_ATTRIBUTE"):
            rec[(a.findtext("TAG") or "").strip()] = (a.findtext("VALUE") or "").strip()
        out[s.get("accession")] = rec
    return out


def _post(url: str, data: dict) -> str:
    body = urllib.parse.urlencode(data).encode()
    with urllib.request.urlopen(url, data=body, timeout=120) as fh:  # noqa: S310 - fixed NCBI host
        return fh.read().decode("utf-8")


def fetch_biosamples(accessions: list[str], *, post: Callable[[str, dict], str] = _post,
                     get: Callable[[str], str] = get_text, sleep=time.sleep) -> dict[str, dict[str, str]]:
    """Every attribute of each BioSample. SAMN records come from NCBI; SAMEA and SAMD from ENA.

    NCBI's efetch reads the digits of a SAMEA accession as one of its own
    record numbers and returns an unrelated sample, so those never go to NCBI,
    and every record returned must be one that was asked for.
    """
    accessions = sorted(set(accessions))
    ncbi = [a for a in accessions if a.startswith("SAMN")]
    out: dict[str, dict[str, str]] = {}
    for i in range(0, len(ncbi), 100):
        batch = ncbi[i:i + 100]
        got = parse_ncbi_biosamples(post(NCBI_EFETCH, {"db": "biosample", "id": ",".join(batch), "retmode": "xml"}))
        if set(got) != set(batch):
            raise SamplesError(f"NCBI returned {len(got)} BioSamples for {len(batch)} asked; "
                               f"unexpected: {sorted(set(got) - set(batch))[:5]}, missing: {sorted(set(batch) - set(got))[:5]}")
        out.update(got)
        sleep(1)
    for acc in accessions:
        if acc in out:
            continue
        got = parse_ena_sample(get(ENA_SAMPLE_XML + acc))
        if set(got) != {acc}:
            raise SamplesError(f"ENA returned {sorted(got)} for {acc}")
        out.update(got)
        sleep(0.3)
    return out


def write_attributes(path: Path, biosamples: dict[str, dict[str, str]]) -> None:
    with Path(path).open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample_accession", "field", "value"])
        for acc in sorted(biosamples):
            for field in sorted(biosamples[acc]):
                w.writerow([acc, field, biosamples[acc][field]])


def read_attributes(path: Path) -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {}
    with Path(path).open(newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out.setdefault(r["sample_accession"], {})[r["field"]] = r["value"]
    return out


def latest_attributes(repo: Path) -> Path | None:
    found = sorted((Path(repo) / "metadata").glob("biosample-attributes-*.tsv"))
    return found[-1] if found else None


# --- runs ------------------------------------------------------------------------

def mirrored_runs(repo: Path) -> list[dict]:
    """Rows of metadata/ena-runs-*.tsv the mirror takes, in the order of data/mirror_projects.yaml."""
    cfg = load_mirror_config(repo)
    order = {p["accession"]: i for i, p in enumerate(cfg["projects"])}
    excluded = set(map(str, cfg.get("exclude_runs") or {}))
    taxids = {str(t) for t in cfg["taxids"]}
    rows: dict[str, dict] = {}
    for table in sorted((Path(repo) / "metadata").glob("ena-runs-*.tsv")):
        with table.open(newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if (r["study_accession"] in order and r["run_accession"] not in excluded
                        and r["library_strategy"] in cfg["library_strategies"]
                        and r["instrument_platform"] in cfg["platforms"]
                        and r["library_source"] in cfg["library_sources"] and r["tax_id"] in taxids):
                    rows[r["run_accession"]] = r
    return sorted(rows.values(), key=lambda r: (order[r["study_accession"]], r["sample_accession"], r["run_accession"]))


# --- per-study rules ---------------------------------------------------------------

def _val(rec: dict, *fields: str) -> str:
    for f in fields:
        v = (rec.get(f) or "").strip()
        if v.lower() not in _MISSING:
            return v
    return ""


def parse_lat_lon(text: str) -> tuple[str, str]:
    """'38.3197 N 123.0551 W' -> ('38.3197', '-123.0551'); ('', '') if not in that form."""
    m = re.fullmatch(r"\s*([0-9.]+)\s*([NS])\s+([0-9.]+)\s*([EW])\s*", text or "")
    if not m:
        return "", ""
    return ("-" if m.group(2) == "S" else "") + m.group(1), ("-" if m.group(4) == "W" else "") + m.group(3)


_REGION_BY_COUNTRY = {
    "Japan": "NW Pacific", "Finland": "Baltic", "Estonia": "Baltic", "Germany": "Baltic",
    "Norway": "NE Atlantic", "Netherlands": "NE Atlantic", "Sweden": "NE Atlantic",
    "United Kingdom": "NE Atlantic", "Portugal": "NE Atlantic",
    "France": "Mediterranean", "Croatia": "Mediterranean", "Algeria": "Mediterranean",
}


def region_of(country: str, lon: str, source_group: str = "", locality: str = "") -> str:
    """Ocean basin. North America is split by longitude; without coordinates, by the
    submitter's group or a Californian locality, else left empty."""
    if country in _REGION_BY_COUNTRY:
        return _REGION_BY_COUNTRY[country]
    if country in {"USA", "Canada"}:
        if lon:
            return "NE Pacific" if float(lon) < -100 else "NW Atlantic"
        if source_group == "Pacific" or re.search(r"California|Bodega", locality):
            return "NE Pacific"
        if source_group:
            return "NW Atlantic"
    return ""


JGI_OWNER = "DOE Joint Genome Institute"

# dataset label, role, and what the study says about clonality.
DATASETS = {
    "PRJNA1237350": ("california_truth_set", "truth_set"),
    "PRJNA701932": ("reference_clone_v3", "reference_clone"),
    "PRJNA41721": ("reference_clone_v1", "reference_clone"),
    "PRJNA887384": ("bodega_tomales", "population"),
    "PRJNA891275": ("canada_atlantic", "pool"),
    "PRJNA887464": ("bodega_common_garden", "population"),
    "PRJNA806459": ("bodega_cultured_clones", "clonal"),
    "PRJEB50028": ("norway", "population"),
    "PRJNA972892": ("finland_clone_ramets", "clonal"),
    "PRJNA575339": ("aland_clone_heat", "clonal"),
    "PRJNA1029757": ("kiel_seedlings", "clonal"),
    "PRJNA557092": ("finland_clone_modules", "clonal"),
    "PRJNA1025927": ("baltic_clonal_lineages", "clonal"),
}


# Site coordinates (lat, lon) and equimolar pool size (shoots) for PRJNA891275
# from Jeffery et al. 2024 (Evol Appl, doi:10.1111/eva.13671),
# Data/allsites_coords.csv (collected 2021).
PRJNA891275_SITES = {
    "MASI": ("44.38990", "-64.27880", 50),
    "SAC": ("44.39665", "-64.23598", 50),
    "L3F": ("44.63534", "-63.29394", 50),
    "SUM": ("46.36505", "-63.79397", 50),
    "POK": ("47.78465", "-64.74825", 50),
    "PRJ": ("43.87538", "-64.90092", 50),
    "SAM": ("44.45540", "-63.58790", 50),
    "NAH": ("42.42000", "-70.92000", 50),
    "RIM": ("48.46688", "-68.51952", 41),
    "SEPT": ("50.24064", "-66.51547", 39),
    "GRB": ("43.07300", "-70.86400", 50),
    "HEB": ("43.86807", "-64.96333", 50),
    "PORT": ("43.66833", "-70.23891", 50),
    "PETI": ("47.40533", "-61.82260", 49),
    "NRIV": ("46.29690", "-60.61450", 50),
    "EBAY": ("46.01493", "-60.38755", 50),
    "POUL": ("45.58269", "-61.00286", 50),
    "JB33": ("53.69680", "-79.12790", 30),
    "JB38": ("53.28084", "-78.97416", 30),
    "BUCK": ("48.59037", "-53.91452", 55),
    "MELM": ("45.65389", "-62.50153", 54),
    "TAYH": ("44.82054", "-62.57191", 50),
    "TSW": ("49.00516", "-123.09348", 30),
}


def describe(bioproject: str, alias: str, rec: dict) -> dict[str, str]:
    """The curated columns for one sample, from its BioSample record and its study's naming."""
    d = {c: "" for c in ("sample_name", "dataset", "role", "site", "site_name", "source_group",
                         "tidal_position", "expected_genet", "collection_date", "notes", "lat",
                         "lon", "country", "region")}
    geo = _val(rec, "geo_loc_name", "geographic location (country and/or sea)")
    d["country"], _, locality = (p.strip() for p in geo.partition(":"))
    d["lat"], d["lon"] = parse_lat_lon(rec.get("lat_lon", ""))
    if not d["lat"]:
        d["lat"] = _val(rec, "geographic location (latitude)")
        d["lon"] = _val(rec, "geographic location (longitude)")
    d["site_name"] = locality
    d["sample_name"] = _val(rec, "sample_name") or alias
    notes = []

    if rec.get("owner") == JGI_OWNER and bioproject not in DATASETS:
        d["dataset"], d["role"] = "jgi_range_wide", "population"
        d["sample_name"] = name = _val(rec, "cultivar")
        prefix = re.match(r"[A-Za-z]+", name).group()
        # Plants named ZM<number> come from six sites told apart only by locality.
        d["site"] = prefix if prefix != "ZM" else "ZM-" + (locality or d["country"]).replace(" ", "_")
        if name.startswith("ZM15"):
            d["site"] = "WN"
            d["site_name"] = "Wales-North"
            d["country"] = "United Kingdom"
            if d["lon"] and float(d["lon"]) > 0:
                d["lon"] = "-" + d["lon"]
            notes.append(
                "registered as Netherlands: Amsterdam (52.9907 N 4.4503 E) due to longitude sign error; "
                "Yu et al. 2023 (doi:10.1038/s41477-023-01464-3) Supplementary Data Table 3 identifies "
                "ZM1501-ZM1512 as Wales-North (WN)"
            )
        elif name.startswith("ZM16"):
            d["site"] = "PO"
            d["site_name"] = "Portugal (Ria Formosa)"
            d["country"] = "Portugal"
            if d["lon"] and float(d["lon"]) > 0:
                d["lon"] = "-" + d["lon"]
            notes.append(
                "registered as Algeria (37.0142 N 7.4932 E) due to longitude sign error; "
                "Yu et al. 2023 (doi:10.1038/s41477-023-01464-3) Supplementary Data Table 3 identifies "
                "ZM1602-ZM1612 as southern Portugal (PO; NE Atlantic geography, clusters genetically with Mediterranean)"
            )
        if prefix == "WAS":
            d["site_name"] = "Washington (Willapa Bay)"
            notes.append(
                "registered as USA: Oregon, but coordinates (46.4740 N 124.0280 W) and Yu et al. 2023 "
                "identify WAS as Willapa Bay, Washington"
            )
        if prefix in {"BBMa", "BBMb"}:
            notes.append(
                "JGI CSP 502951 Bodega Bay sample group not included in Yu et al. 2023's 16-population table; "
                "shares registered coordinates with BB, do not treat as a separate spatial site"
            )
        elif prefix == "BB":
            notes.append("shares registered coordinates with BBMa and BBMb; what separates them is not registered")
    else:
        d["dataset"], d["role"] = DATASETS[bioproject]

    if bioproject == "PRJNA1237350":
        d["site"] = re.sub(r",? ?(San Diego, )?California$", "", locality)
        if d["sample_name"].startswith("ZmarH1102_"):
            notes.append("mesocosm shade experiment, replicate of hybrid ZmarH1102; whether replicates are one genet is not registered")
    elif bioproject in {"PRJNA701932", "PRJNA41721"}:
        d["expected_genet"] = "Finnish_reference_clone"
        d["site"] = "Finland_reference"
        if not d["country"]:
            d["country"] = "Finland"
            notes.append("no location on this BioSample; Finland is from the project description")
        notes.append("reads behind a reference assembly; that v1 and v3.1 used the same genet is to be confirmed")
    elif bioproject == "PRJNA887384":
        bay, site = locality.split(", ")[-2:]   # "California, <county>, <bay>, <site>"
        d["site"], d["site_name"], d["source_group"] = d["sample_name"][:4], site, bay
        d["tidal_position"] = _val(rec, "isolation_source")
    elif bioproject == "PRJNA891275":
        d["site"], d["site_name"] = d["sample_name"].rsplit("_", 1)[0], rec.get("title", "")
        d["source_group"] = _val(rec, "ecotype")
        if d["site"] in PRJNA891275_SITES:
            lat, lon, pool_n = PRJNA891275_SITES[d["site"]]
            d["lat"], d["lon"] = lat, lon
            d["collection_date"] = "2021"
            notes.append(
                f"Pool-seq ({pool_n} shoots pooled equimolarly; Jeffery et al. 2024, "
                "doi:10.1111/eva.13671): do not use for diploid genotyping or genet assignment; "
                "coordinates and 2021 collection year from study metadata"
            )
        else:
            notes.append(f"no coordinates registered; nearest place registered: {locality}")
    elif bioproject == "PRJNA887464":
        d["site"] = "Bodega_Harbor"
        d["site_name"] = locality.split(", ")[-1]
    elif bioproject == "PRJNA806459":
        d["site"] = "Bodega_Harbor"
        d["expected_genet"] = f"Bodega_cultured_{d['sample_name'][0]}"
        notes.append("study title says two clones; genet read from the G/R prefix of the sample name")
    elif bioproject == "PRJEB50028":
        d["site"] = d["site_name"] = rec.get("description", "")
        notes.append(
            "ECOGENOME project (Center for Coastal Research, Univ. of Agder; RCN 280453); "
            "registered as WGA, sample records say 'Illumina paired end'; "
            "Batch 27 copy-number QC found no amplification depth bias (BUSCO CN MAD*sqrt(depth) = 0.42)"
        )
    elif bioproject == "PRJNA972892":
        d["site"], d["expected_genet"] = "Angso", "Angso_clone_ramets"
        notes.append("five ramets of one clone per the study title; same site as PRJNA557092, same genet not registered")
    elif bioproject == "PRJNA575339":
        d["site"], d["expected_genet"] = "Hinderbengtsviken", "Aland_clone"
        d["source_group"] = _val(rec, "treatment")
        notes.append("one clone per the study title; heat-stress experiment, treatment in source_group")
    elif bioproject == "PRJNA1029757":
        d["site"] = "Kiel"
        notes.append("seedlings, so distinct genets are expected")
    elif bioproject == "PRJNA557092":
        d["site"], d["expected_genet"] = "Angso", "Angso_clone_modules"
        notes.append("one clonal lineage per the study title")
    elif bioproject == "PRJNA1025927":
        d["site"] = _val(rec, "population").split(",")[0]
        d["site_name"] = _val(rec, "population")
        d["expected_genet"] = _val(rec, "clone")
        notes.append(f"ramet {_val(rec, 'ramet')} of the registered clone")
    d["region"] = region_of(d["country"], d["lon"], d["source_group"], locality)
    d["notes"] = "; ".join(notes)
    return d


# --- the table -------------------------------------------------------------------

def _safe(name: str) -> str:
    return _UNSAFE.sub("_", name.strip()).strip("._-")


def sample_ids(names: dict[str, tuple[str, str]]) -> dict[str, str]:
    """sample_accession -> sample_id from {accession: (bioproject, name)}.

    The submitter's name made path-safe; prefixed with the BioProject when two
    samples would otherwise share a name ignoring case (macOS file systems do);
    the accession when there is no name.
    """
    safe = {acc: _safe(name) for acc, (_, name) in names.items()}
    counts: dict[str, int] = {}
    for s in safe.values():
        counts[s.lower()] = counts.get(s.lower(), 0) + 1
    out = {}
    for acc, (bioproject, _) in names.items():
        s = safe[acc]
        out[acc] = acc if not s else s if counts[s.lower()] == 1 else f"{bioproject}_{s}"
    if len({v.lower() for v in out.values()}) != len(out):
        raise SamplesError("sample_id is not unique after prefixing")
    return out


def build_rows(runs: list[dict], biosamples: dict[str, dict[str, str]]) -> list[dict]:
    """One row per run, in the order given."""
    missing = sorted({r["sample_accession"] for r in runs} - set(biosamples))
    if missing:
        raise SamplesError(f"{len(missing)} sample(s) have no BioSample record in the attributes file: {missing[:5]}; "
                           "run `zostera samples --fetch`")
    curated = {}
    for r in runs:
        acc = r["sample_accession"]
        if acc not in curated:
            curated[acc] = describe(r["study_accession"], r.get("sample_alias", ""), biosamples[acc])
    ids = sample_ids({acc: (next(r["study_accession"] for r in runs if r["sample_accession"] == acc), c["sample_name"])
                      for acc, c in curated.items()})
    bases: dict[str, int] = {}
    for r in runs:
        bases[r["sample_accession"]] = bases.get(r["sample_accession"], 0) + int(r["base_count"] or 0)

    rows = []
    for r in runs:
        acc = r["sample_accession"]
        c, rec = curated[acc], biosamples[acc]
        date = _val(rec, "collection_date") or (r.get("collection_date") or "") or c["collection_date"]
        row = {
            "sample_id": ids[acc], "sample_accession": acc, "bioproject": r["study_accession"],
            "run_accession": r["run_accession"], "species": r["scientific_name"], "tax_id": r["tax_id"],
            "sample_alias": c["sample_name"],
            "collection_date": "" if date.lower() in _MISSING else date,
            "genet_id": "", "library_strategy": r["library_strategy"], "layout": r["library_layout"],
            "instrument_model": r["instrument_model"], "base_count": r["base_count"],
            "run_depth_x": f"{int(r['base_count'] or 0) / GENOME_BP:.1f}",
            "sample_depth_x": f"{bases[acc] / GENOME_BP:.1f}",
            "include": "yes", "exclude_reason": "",
        }
        if int(r["base_count"] or 0) < MIN_RUN_BASES:
            row["include"] = "no"
            row["exclude_reason"] = f"run registered with {int(r['base_count'] or 0):,} bases"
        elif r["run_accession"] in UNUSABLE_RUNS:
            row["include"] = "no"
            row["exclude_reason"] = UNUSABLE_RUNS[r["run_accession"]]
        row.update({k: c[k] for k in ("dataset", "role", "site", "site_name", "source_group", "country", "region",
                                      "lat", "lon", "tidal_position", "expected_genet", "notes")})
        rows.append(row)
    return rows


def render(rows: list[dict]) -> str:
    buf = io.StringIO()
    w = csv.DictWriter(buf, COLUMNS, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


def write_samples(path: Path, rows: list[dict]) -> None:
    Path(path).write_text(render(rows))


def summarize(rows: list[dict]) -> list[dict]:
    """One line per dataset: samples, runs, sites, expected genets, depth range."""
    out: dict[str, dict] = {}
    for r in rows:
        s = out.setdefault(r["dataset"], {"dataset": r["dataset"], "role": r["role"], "_s": {}, "runs": 0,
                                          "_sites": set(), "_genets": set(), "_coord": set()})
        s["runs"] += 1
        s["_s"][r["sample_accession"]] = float(r["sample_depth_x"])
        s["_sites"].add(r["site"])
        if r["expected_genet"]:
            s["_genets"].add(r["expected_genet"])
        if r["lat"]:
            s["_coord"].add(r["sample_accession"])
    return [{"dataset": s["dataset"], "role": s["role"], "samples": len(s["_s"]), "runs": s["runs"],
             "sites": len(s["_sites"]), "expected_genets": len(s["_genets"]) or "",
             "with_coords": len(s["_coord"]),
             "depth_x": f"{min(s['_s'].values()):.0f}-{max(s['_s'].values()):.0f}"} for s in out.values()]
