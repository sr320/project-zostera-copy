"""One row per aligned plant: is this alignment fit for copy number? (PLAN.md 3.3)

Reads what workflows/align leaves for each plant:

- ``alignments/<BP>/<sample>/qc/<run>.fastp.json``: reads in and out of trimming, Q30
- ``.../qc/<sample>.<ASM>.flagstat.txt``: mapping rate, proper pairs
- ``.../qc/<sample>.<ASM>.stats.txt``: insert size, error rate, MAPQ 0 share
- ``.../qc/<sample>.<ASM>.markdup.txt``: duplication, estimated library size
- ``.../qc/<sample>.<ASM>.idxstats.txt``: reads per sequence, so the organelle share
- ``depth/<BP>/<sample>/<sample>.<ASM>.w500.q{0,20}.regions.bed.gz``: nuclear depth
- ``<bundle>/windows/windows_500.tsv.gz``: which windows are callable

Organelle sequences are the reference bundle's ``features/organelles.bed``
(docs/workflows.md, Organelles). Its name column is the compartment
(``chloroplast``, ``mitochondrion``), or that with ``_like`` for scaffolds that
are only partly organelle; those are counted apart, and stay nuclear for depth.

Nuclear depth is the median mosdepth mean over the **callable** nuclear
windows: full-length 500 bp windows off the organelles with at most 1 % N and
mean mappability of at least 0.9, the mask copy number fits on (without its
chromosome-length cut). Eelgrass is repeat-rich: in the JS201 pilot only about
a third of windows pass, and the median over every window (22x at MAPQ 0,
15x at MAPQ 20) sat far below the depth of the mappable genome (26x), with
only a quarter of windows near it. ``nuclear_depth_all_q0`` keeps that
every-window median for comparison. Evenness is the share of callable windows
within half to one and a half times the median. Without the windows table the
callable set falls back to every nuclear window, with a note.

The plant's metadata (dataset, site, region, coordinates, nominal depth) come
from metadata/samples.tsv. Heterozygosity and ploidy need variant calls, and
are not here.

Each plant's summary is cached as ``qc/<sample>.<ASM>.alignment_qc.json`` next
to its other QC files and rebuilt when any input is newer.
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import statistics
from collections.abc import Callable
from pathlib import Path

from zostera import __version__

WINDOW = 500
SUMMARY_VERSION = 2
MIN_MAPPABILITY = 0.9   # as copynumber.Params
MAX_N_FRAC = 0.01

# A plant is flagged, not dropped: the threshold is a prompt to look.
FLAGS = {
    "low_depth": ("nuclear_depth_q20", "<", 10.0),
    "low_mapping": ("mapped_pct", "<", 90.0),
    "high_duplication": ("duplication_pct", ">", 30.0),
    "high_organelle": ("organelle_pct", ">", 50.0),
    "uneven": ("evenness_q20", "<", 0.80),
    "high_mq0": ("mq0_pct", ">", 50.0),     # JS201, the first real plant: 34 %
}

METADATA = ["dataset", "role", "species", "site", "site_name", "country", "region", "lat", "lon",
            "collection_date", "genet_id", "sample_depth_x"]

COLUMNS = (["sample_id", "bioproject", "assembly", "runs"] + METADATA
           + ["reads_raw", "reads_trimmed_pct", "q30_pct", "reads_primary", "mapped_pct", "properly_paired_pct",
              "mq0_pct", "error_rate", "insert_size_mean", "insert_size_sd", "duplication_pct",
              "estimated_library_size", "chloroplast_pct", "mitochondrion_pct", "organelle_pct",
              "organelle_like_pct", "unplaced_pct", "callable_pct", "nuclear_depth_q0", "nuclear_depth_q20",
              "nuclear_depth_all_q0",
              "q20_over_q0", "evenness_q20", "chloroplast_over_nuclear", "downsampled_to", "flags"])


class AlignQCError(RuntimeError):
    pass


# ---------------------------------------------------------------- parsers

def parse_flagstat(text: str) -> dict:
    """QC-passed counts by label: 'primary', 'primary mapped', 'properly paired', ..."""
    out = {}
    for line in text.splitlines():
        n, sep, rest = line.partition(" + ")
        if sep and n.isdigit():
            label = rest.split(" ", 1)[1].split(" (")[0].strip() if " " in rest else ""
            out[label] = int(n)
    return out


def parse_stats(text: str) -> dict:
    """samtools stats `SN` lines, keyed by their label without the colon."""
    out = {}
    for line in text.splitlines():
        if line.startswith("SN\t"):
            f = line.split("\t")
            out[f[1].rstrip(":")] = float(f[2])
    return out


def parse_markdup(text: str) -> dict:
    out = {}
    for line in text.splitlines():
        k, _, v = line.partition(":")
        if k != "COMMAND" and v.strip().lstrip("-").isdigit():
            out[k.strip()] = int(v)
    return out


def parse_idxstats(text: str) -> dict[str, tuple[int, int, int]]:
    """Sequence -> (length, mapped reads, unmapped reads placed there); '*' holds the fully unmapped."""
    out = {}
    for line in text.splitlines():
        f = line.split("\t")
        if len(f) >= 4:
            out[f[0]] = (int(f[1]), int(f[2]), int(f[3]))
    return out


def read_fastp(paths: list[Path]) -> dict:
    """Reads before and after trimming, and the Q30 share of kept bases, over a plant's runs."""
    before = after = q30 = bases = 0
    for p in paths:
        s = json.loads(p.read_text())["summary"]
        before += s["before_filtering"]["total_reads"]
        after += s["after_filtering"]["total_reads"]
        q30 += s["after_filtering"]["q30_bases"]
        bases += s["after_filtering"]["total_bases"]
    return {"reads_raw": before, "reads_after": after, "q30_rate": q30 / bases if bases else None}


def load_organelles(bundle: Path) -> dict[str, str]:
    """Sequence name -> compartment label from features/organelles.bed (empty if the file is absent)."""
    path = bundle / "features" / "organelles.bed"
    if not path.exists():
        return {}
    out = {}
    for line in path.read_text().splitlines():
        if line and not line.startswith("#"):
            f = line.split("\t")
            out[f[0]] = f[3] if len(f) > 3 else "organelle"
    return out


def windows_path(bundle: Path) -> Path:
    return bundle / "windows" / f"windows_{WINDOW}.tsv.gz"


def callable_windows(bundle: Path, skip: set[str]) -> tuple[set[tuple[str, int]], int] | None:
    """Starts of the callable nuclear windows, and how many full-length nuclear windows there are.

    None when the bundle has no windows table (workflows/reference not run).
    """
    path = windows_path(bundle)
    if not path.exists():
        return None
    ok, total = set(), 0
    with gzip.open(path, "rt") as fh:
        next(fh)
        for line in fh:
            c, s, e, _gc, nf, mp = line.rstrip("\n").split("\t")[:6]
            if c in skip or int(e) - int(s) != WINDOW:
                continue
            total += 1
            if nf not in ("NA", "") and mp not in ("NA", "") and float(nf) <= MAX_N_FRAC \
                    and float(mp) >= MIN_MAPPABILITY:
                ok.add((c, int(s)))
    return ok, total


def window_depths(path: Path, skip: set[str], keep: set[tuple[str, int]] | None = None,
                  window: int = WINDOW) -> list[float]:
    """mosdepth means of full-length windows on sequences not in `skip` (and in `keep`, if given)."""
    out = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            c, s, e, d = line.split("\t")[:4]
            if c not in skip and int(e) - int(s) == window and (keep is None or (c, int(s)) in keep):
                out.append(float(d))
    return out


def mean_depth(path: Path, names: set[str]) -> float | None:
    """Length-weighted mean depth over the windows of these sequences."""
    num = den = 0.0
    with gzip.open(path, "rt") as fh:
        for line in fh:
            c, s, e, d = line.split("\t")[:4]
            if c in names:
                n = int(e) - int(s)
                num += n * float(d)
                den += n
    return num / den if den else None


# ---------------------------------------------------------------- per plant

def _pct(a, b) -> float | None:
    return round(100 * a / b, 3) if b else None


def _r(x, n=3):
    return None if x is None or (isinstance(x, float) and math.isnan(x)) else round(x, n)


def sample_paths(results: Path, bioproject: str, sample: str, asm: str) -> dict:
    qc = results / "alignments" / bioproject / sample / "qc"
    dep = results / "depth" / bioproject / sample
    return {"qc_dir": qc,
            **{k: qc / f"{sample}.{asm}.{k}.txt" for k in ("flagstat", "stats", "markdup", "idxstats")},
            **{f"w_q{t}": dep / f"{sample}.{asm}.w{WINDOW}.q{t}.regions.bed.gz" for t in (0, 20)},
            "summary": qc / f"{sample}.{asm}.alignment_qc.json"}


def summarise_sample(results: Path, bioproject: str, sample: str, asm: str, organelles: dict[str, str],
                     callable_set: tuple[set[tuple[str, int]], int] | None = None) -> dict:
    p = sample_paths(results, bioproject, sample, asm)
    missing = [str(p[k]) for k in ("flagstat", "stats", "markdup", "idxstats", "w_q0", "w_q20") if not p[k].exists()]
    if missing:
        raise AlignQCError(f"{sample}: missing {', '.join(missing)}")
    fastp = sorted(p["qc_dir"].glob("*.fastp.json"))
    fs = parse_flagstat(p["flagstat"].read_text())
    st = parse_stats(p["stats"].read_text())
    md = parse_markdup(p["markdup"].read_text())
    idx = parse_idxstats(p["idxstats"].read_text())
    fp = read_fastp(fastp) if fastp else {"reads_raw": None, "reads_after": None, "q30_rate": None}

    mapped = sum(m for name, (_, m, _) in idx.items() if name != "*")
    by_label: dict[str, int] = {}
    for name, label in organelles.items():
        by_label[label] = by_label.get(label, 0) + idx.get(name, (0, 0, 0))[1]
    cp = by_label.get("chloroplast", 0)
    mt = by_label.get("mitochondrion", 0)
    like = sum(n for lab, n in by_label.items() if lab.endswith("_like"))
    true_org = {n for n, lab in organelles.items() if not lab.endswith("_like")}
    unplaced = sum(m for name, (_, m, _) in idx.items() if name.startswith("scaffold_") and name not in organelles)

    keep = callable_set[0] if callable_set else None
    depth = {}
    for t in (0, 20):
        w = window_depths(p[f"w_q{t}"], true_org, keep)
        if not w:
            raise AlignQCError(f"{sample}: no callable nuclear {WINDOW} bp windows in {p[f'w_q{t}']}")
        med = statistics.median(w)
        depth[t] = {"median": med,
                    "evenness": sum(0.5 * med <= x <= 1.5 * med for x in w) / len(w) if med > 0 else 0.0}
    cp_names = {n for n, lab in organelles.items() if lab == "chloroplast"}
    cp_depth = mean_depth(p["w_q0"], cp_names) if cp_names else None

    primary = fs.get("primary") or fs.get("in total")
    return {
        "summary_version": SUMMARY_VERSION, "zostera_version": __version__,
        "sample_id": sample, "bioproject": bioproject, "assembly": asm,
        "runs": ",".join(f.name.split(".fastp.json")[0] for f in fastp),
        "reads_raw": fp["reads_raw"],
        "reads_trimmed_pct": _pct(fp["reads_raw"] - fp["reads_after"], fp["reads_raw"]) if fp["reads_raw"] else None,
        "q30_pct": _r(100 * fp["q30_rate"], 2) if fp["q30_rate"] is not None else None,
        "reads_primary": primary,
        "mapped_pct": _pct(fs.get("primary mapped", fs.get("mapped", 0)), primary),
        "properly_paired_pct": _pct(fs.get("properly paired", 0), primary) if st.get("reads paired") else None,
        "mq0_pct": _pct(st.get("reads MQ0", 0), st.get("reads mapped", 0)),
        "error_rate": _r(st.get("error rate"), 5),
        "insert_size_mean": _r(st.get("insert size average"), 1) if st.get("reads paired") else None,
        "insert_size_sd": _r(st.get("insert size standard deviation"), 1) if st.get("reads paired") else None,
        "duplication_pct": _pct(md.get("DUPLICATE TOTAL", 0), md.get("EXAMINED", 0)),
        "estimated_library_size": md.get("ESTIMATED_LIBRARY_SIZE"),
        "chloroplast_pct": _pct(cp, mapped), "mitochondrion_pct": _pct(mt, mapped),
        "organelle_pct": _pct(cp + mt, mapped), "organelle_like_pct": _pct(like, mapped),
        "unplaced_pct": _pct(unplaced, mapped),
        "callable_pct": _pct(len(callable_set[0]), callable_set[1]) if callable_set else None,
        "nuclear_depth_q0": _r(depth[0]["median"], 2), "nuclear_depth_q20": _r(depth[20]["median"], 2),
        "nuclear_depth_all_q0": _r(statistics.median(window_depths(p["w_q0"], true_org)), 2),
        "q20_over_q0": _r(depth[20]["median"] / depth[0]["median"], 3) if depth[0]["median"] else None,
        "evenness_q20": _r(depth[20]["evenness"], 3),
        "chloroplast_over_nuclear": _r(cp_depth / depth[0]["median"], 1) if cp_depth and depth[0]["median"] else None,
    }


def downsampled_to(results: Path, bioproject: str, sample: str, asm: str) -> str:
    """Depths the align workflow downsampled this plant to ("40,30,15"), from its ds<X>.json files."""
    qc = sample_paths(results, bioproject, sample, asm)["qc_dir"]
    depths = []
    for f in qc.glob(f"{sample}.{asm}.ds*.json"):
        x = f.name[len(f"{sample}.{asm}.ds"):-len(".json")]
        if x.isdigit():
            depths.append(int(x))
    return ",".join(str(d) for d in sorted(depths, reverse=True))


def flags(row: dict) -> list[str]:
    out = []
    for name, (col, op, limit) in FLAGS.items():
        v = row.get(col)
        if v is not None and ((op == "<" and v < limit) or (op == ">" and v > limit)):
            out.append(name)
    return out


def cached_summary(results: Path, bioproject: str, sample: str, asm: str, organelles: dict[str, str],
                   force: bool = False, callable_set=None, bundle: Path | None = None) -> dict:
    p = sample_paths(results, bioproject, sample, asm)
    inputs = [p[k] for k in ("flagstat", "stats", "markdup", "idxstats", "w_q0", "w_q20")]
    if bundle is not None and windows_path(bundle).exists():
        inputs.append(windows_path(bundle))
    inputs += sorted(p["qc_dir"].glob("*.fastp.json"))
    out = p["summary"]
    if not force and out.exists() and all(x.exists() for x in inputs) \
            and out.stat().st_mtime >= max(x.stat().st_mtime for x in inputs):
        cached = json.loads(out.read_text())
        if cached.get("summary_version") == SUMMARY_VERSION:
            return cached
    s = summarise_sample(results, bioproject, sample, asm, organelles, callable_set)
    tmp = out.with_suffix(".part")
    tmp.write_text(json.dumps(s, indent=1) + "\n")
    tmp.replace(out)
    return s


# ---------------------------------------------------------------- cohort

def find_samples(results: Path, asm: str, bioprojects: list[str] | None = None) -> list[tuple[str, str]]:
    """(BioProject, sample) for every plant with a finished alignment to `asm`."""
    base = results / "alignments"
    if not base.is_dir():
        raise AlignQCError(f"{base} not found")
    bps = bioprojects or sorted(d.name for d in base.iterdir() if d.is_dir())
    out = []
    for bp in bps:
        d = base / bp
        if not d.is_dir():
            raise AlignQCError(f"{d} not found")
        out += [(bp, s.name) for s in sorted(d.iterdir())
                if (s / "qc" / f"{s.name}.{asm}.flagstat.txt").exists()]
    return out


def sample_metadata(repo: Path) -> dict[str, dict]:
    path = Path(repo) / "metadata" / "samples.tsv"
    if not path.exists():
        return {}
    out: dict[str, dict] = {}
    with path.open(newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out.setdefault(r["sample_id"], r)
    return out


def build(results: Path, repo: Path, asm: str, bundle: Path, *, bioprojects: list[str] | None = None,
          force: bool = False, log: Callable[[str], None] = print) -> tuple[list[dict], list[str]]:
    """Rows for every aligned plant, and notes (failures, plants not in the sample table)."""
    organelles = load_organelles(bundle)
    notes = []
    if not organelles:
        notes.append(f"{bundle}/features/organelles.bed not found: no organelle share, depth over every sequence")
    true_org = {n for n, lab in organelles.items() if not lab.endswith("_like")}
    callable_set = callable_windows(bundle, true_org)
    if callable_set is None:
        notes.append(f"{windows_path(bundle)} not found: nuclear depth over every window, not only callable ones")
    meta = sample_metadata(repo)
    rows = []
    for bp, sample in find_samples(results, asm, bioprojects):
        try:
            s = cached_summary(results, bp, sample, asm, organelles, force, callable_set, bundle)
        except (AlignQCError, OSError, ValueError, KeyError) as exc:
            notes.append(f"{bp}/{sample}: {exc}")
            continue
        m = meta.get(sample)
        if m is None:
            notes.append(f"{sample} is not in metadata/samples.tsv")
            m = {}
        row = {**{k: s.get(k) for k in COLUMNS}, **{k: m.get(k, "") for k in METADATA}}
        row["downsampled_to"] = downsampled_to(results, bp, sample, asm)
        row["flags"] = ";".join(flags(row))
        rows.append(row)
    log(f"{len(rows)} plant(s) summarised")
    return rows, notes


def write(rows: list[dict], path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".part")
    with tmp.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(COLUMNS)
        for r in rows:
            w.writerow(["NA" if r.get(c) is None else r[c] for c in COLUMNS])
    tmp.replace(path)
    return path
