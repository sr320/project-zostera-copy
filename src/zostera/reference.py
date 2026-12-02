"""Fetch, verify and derive a reference bundle: a genome samples are aligned to or compared with.

A bundle lives in ``$ZOSTERA_REFERENCE/<NAME>/`` (default
``data/reference/<NAME>/``, not committed) and, once uploaded, in
``reference/<NAME>/`` on gannet. NAME is the NCBI accession for an NCBI
assembly and the assembly_id otherwise. This step writes:

* ``genomic.fna``        genome FASTA
* ``genomic.gff3``       annotation as the source publishes it (``genomic.gtf`` from RefSeq)
* ``chrom.sizes``        sequence name and length
* ``features/genes.bed`` BED6 per gene, for per-gene depth
* ``features/exons.bed`` BED6 per exon, de-duplicated
* ``gene_info.tsv``      gene id, symbol, description, biotype, position

Organelle reads are a large share of a leaf library, and must land on
organelle sequence, not on nuclear insertions of organelle DNA (PLAN.md 3.3).
Two cases, both recorded in ``features/organelles.bed`` (one interval per
organelle sequence, named by compartment):

* The assembly already holds its organelle genomes as scaffolds (v3.1 does).
  They are listed under ``organelle_scaffolds`` for the assembly, with any
  scaffold only partly organelle-like under ``organelle_like_scaffolds``, and
  checked against the genome's names and lengths. Nothing is added.
* The assembly is registered with ``organelle_decoys: true``: the organelle
  genomes marked ``decoy: true`` under ``organelles:`` are fetched from NCBI
  nuccore into ``organelles.fna``, and ``alignment.fna`` is ``genomic.fna``
  followed by them.

``reference_provenance.json`` names the FASTA to align to (``alignment_fasta``:
``alignment.fna`` with decoys, else ``genomic.fna``), so the workflows need not
know which case a bundle is.

plus the compressed originals, ``reference_provenance.json`` (sources,
checksums, derivation rules) and ``DATA_USE.txt`` (the source's terms and the
acknowledgment it asks for; docs/data_use.md). Every download is checked against the MD5 its
host publishes before use.

Three sources, named by ``source:`` in data/reference/genome_assemblies.yaml:

* ``ncbi``           NCBI's genomes FTP; files and MD5s read from its listing
                     and ``md5checksums.txt``. Annotation only for RefSeq.
* ``figshare``       the files registered under the assembly, found in the
                     Figshare article its DOI names. No login.
* ``jgi_phytozome``  the files registered under the assembly, found in JGI's
                     file list for the Phytozome genome. Listing is public.
                     With ``public_mirror`` registered (JGI's Phytozome bundle
                     directory at NERSC) the files come from there, no login.
                     Without it, downloading needs a JGI token in
                     ``ZOSTERA_JGI_TOKEN``, or the file put in the bundle
                     directory by hand.

For the last two, the registry holds each file's name, size and MD5. The
host's current listing must agree with it, so a file replaced upstream stops
the fetch rather than silently changing the reference.

The compute-heavy parts (faidx, bwa-mem2 index, mappability, BUSCO
single-copy genes, window tracks) are built into the same directory by
``workflows/reference`` (docs/workflows.md), on ``alignment_fasta``.

Adapted from project-herring-copy's src/herring/reference.py
(VENDORED_FROM_HERRING.md), itself from project-white-whale: the Figshare and
JGI sources, the GFF3 feature reader and the organelle decoys are new here.
"""
from __future__ import annotations

import gzip
import json
import os
import re
import shutil
import urllib.error
import urllib.parse
import urllib.request
from datetime import date
from pathlib import Path

import yaml

from zostera.checksums import md5_file, sha256_file
from zostera.net import get_text

NCBI_GENOMES_BASE = "https://ftp.ncbi.nlm.nih.gov/genomes/all"
TIMEOUT = 300
PROVENANCE_NAME = "reference_provenance.json"
DATA_USE_NAME = "DATA_USE.txt"
BUNDLER_VERSION = "1.1.0"   # 1.1: organelle decoys, alignment_fasta
ASSEMBLIES = Path("data") / "reference" / "genome_assemblies.yaml"

GENOME_FILE = {"_genomic.fna.gz": "genomic.fna"}
ANNOTATION_FILE = {"_genomic.gtf.gz": "genomic.gtf"}

FEATURE_RULES = {
    "gtf": {
        "genes": "GTF `gene` features; name = NCBI GeneID; score column = gene_biotype",
        "exons": "GTF `exon` features of every transcript, de-duplicated by (chrom, start, end, strand, gene)",
    },
    "gff3": {
        "genes": "GFF3 `gene` features; name = the Name attribute, else ID; score column = '.'",
        "exons": "GFF3 `exon` features (CDS and UTR features where a file has no exon lines), assigned to a "
                 "gene through Parent, de-duplicated by (chrom, start, end, strand, gene)",
    },
}

FIGSHARE_API = "https://api.figshare.com/v2/articles"
JGI_FILE_LIST = "https://files.jgi.doe.gov/phytozome_file_list/"
JGI_DOWNLOAD = "https://files-download.jgi.doe.gov/download_files"
JGI_TOKEN_ENV = "ZOSTERA_JGI_TOKEN"
SOURCES = ("ncbi", "figshare", "jgi_phytozome")
# Registry file roles -> name in the bundle. The first annotation role present wins:
# Phytozome's gene.gff3 has no exon lines, its gene_exons.gff3 does.
ANNOTATION_ROLES = ("gene_exons_gff3", "genes_gff3")
EXTRA_ROLES = ("readme", "data_policy")   # kept under their own names, as published
NCBI_EFETCH_FASTA = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id="
GENOME_FASTA = "genomic.fna"
ORGANELLES_FASTA = "organelles.fna"
ALIGNMENT_FASTA = "alignment.fna"
COMPARTMENTS = ("chloroplast", "mitochondrion")
_IUPAC = set("ACGTURYSWKMBDHVN")
GENE_INFO_COLUMNS = ["gene_id", "symbol", "description", "biotype", "chrom", "start", "end", "strand"]


class ReferenceError(RuntimeError):
    """A bundle could not be fetched, or does not match what was recorded."""


# --- assemblies ----------------------------------------------------------------

def load_assemblies(repo: Path) -> list[dict]:
    return yaml.safe_load((Path(repo) / ASSEMBLIES).read_text())["assemblies"]


def load_organelles(repo: Path) -> list[dict]:
    """The `organelles:` list of the registry: accession, compartment, length, and whether it is a decoy."""
    return yaml.safe_load((Path(repo) / ASSEMBLIES).read_text()).get("organelles") or []


def resolve_assembly(repo: Path, value: str | None = None) -> dict:
    """The registered assembly named by id or accession; the default one when value is None."""
    assemblies = load_assemblies(repo)
    if value is None:
        defaults = [a for a in assemblies if a.get("default")]
        if len(defaults) != 1:
            raise ReferenceError(f"{ASSEMBLIES} must mark exactly one assembly `default: true`.")
        return defaults[0]
    for a in assemblies:
        if value in (a["assembly_id"], a.get("ncbi_assembly_accession"), a.get("genbank_accession")):
            return a
    raise ReferenceError(f"{value!r} is not in {ASSEMBLIES}; register it first.")


def source_of(record: dict) -> str:
    source = record.get("source", "ncbi")
    if source not in SOURCES:
        raise ReferenceError(f"{record['assembly_id']}: source {source!r} is not one of {SOURCES}")
    return source


def registered_file(record: dict, roles: tuple[str, ...]) -> dict | None:
    """The first file registered under the assembly with one of these roles, in the order given."""
    by_role = {f["role"]: f for f in record.get("files") or []}
    return next((by_role[r] for r in roles if r in by_role), None)


def annotated(record: dict) -> bool:
    if source_of(record) == "ncbi":
        # Only RefSeq's GTF is read. A GenBank assembly with a submitter annotation is fetched genome-only.
        return record["ncbi_assembly_accession"].startswith("GCF_") and bool(record.get("annotation_release"))
    return registered_file(record, ANNOTATION_ROLES) is not None


def bundle_name(record: dict) -> str:
    return record.get("ncbi_assembly_accession") or record["assembly_id"]


def default_bundle_dir(repo: Path, name: str) -> Path:
    base = os.environ.get("ZOSTERA_REFERENCE")
    return (Path(base) if base else Path(repo) / "data" / "reference") / name


# --- NCBI genomes FTP ----------------------------------------------------------

def accession_dir_url(accession: str) -> str:
    """Parent directory holding one assembly's folder, e.g. .../GCF/040/183/275/."""
    m = re.fullmatch(r"(GC[AF])_(\d{3})(\d{3})(\d{3})\.\d+", accession)
    if not m:
        raise ReferenceError(f"not an NCBI assembly accession: {accession!r}")
    prefix, a, b, c = m.groups()
    return f"{NCBI_GENOMES_BASE}/{prefix}/{a}/{b}/{c}/"


def find_assembly_folder(listing_html: str, accession: str) -> str:
    """The folder ``<accession>_<assembly name>`` in a directory listing (read, not reconstructed)."""
    names = set(re.findall(rf'href="({re.escape(accession)}_[^"/]+)/?"', listing_html))
    if len(names) != 1:
        raise ReferenceError(f"expected one folder for {accession} in the NCBI listing, found {sorted(names)}")
    return names.pop()


def parse_md5_listing(text: str) -> dict[str, str]:
    """``md5checksums.txt`` -> {file name: md5}."""
    out = {}
    for line in text.splitlines():
        parts = line.split()
        if len(parts) == 2:
            out[parts[1].removeprefix("./")] = parts[0]
    return out


def _http_get_text(url: str) -> str:
    return get_text(url, timeout=TIMEOUT)


class _AuthStaysOnHost(urllib.request.HTTPRedirectHandler):
    """Follow redirects, but never carry an Authorization header to another host."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        new = super().redirect_request(req, fp, code, msg, headers, newurl)
        if new is not None and urllib.parse.urlsplit(newurl).hostname != urllib.parse.urlsplit(req.full_url).hostname:
            for store in (new.headers, new.unredirected_hdrs):
                for key in [k for k in store if k.lower() == "authorization"]:
                    del store[key]
        return new


def _download_with_headers(url: str, dest: Path, headers: dict[str, str]) -> None:
    """One authenticated download via <dest>.part. The files are small; a failure is reported, not retried."""
    part = dest.with_name(dest.name + ".part")
    opener = urllib.request.build_opener(_AuthStaysOnHost)
    try:
        with opener.open(urllib.request.Request(url, headers=headers), timeout=TIMEOUT) as resp, \
                open(part, "wb") as out:
            shutil.copyfileobj(resp, out, length=1 << 20)
    except urllib.error.HTTPError as exc:
        part.unlink(missing_ok=True)
        hint = " (the token was refused or has expired)" if exc.code in (401, 403) else ""
        raise ReferenceError(f"{url}: HTTP {exc.code}{hint}") from None
    part.replace(dest)


def _http_download(url: str, dest: Path, headers: dict[str, str] | None = None) -> None:
    """Download via <dest>.part. Without headers, retrying and resuming a partial file."""
    if headers:
        _download_with_headers(url, dest, headers)
        return
    from zostera.mirror import MirrorError, download

    try:
        download(url, dest)
    except MirrorError as exc:
        raise ReferenceError(f"download failed: {exc}") from None


def _decompress(src: Path, dest: Path) -> None:
    tmp = dest.with_name(dest.name + ".part")
    with gzip.open(src, "rb") as fin, open(tmp, "wb") as fout:
        shutil.copyfileobj(fin, fout, length=1 << 20)
    tmp.replace(dest)


# --- organelle decoys -------------------------------------------------------------

def parse_fasta_text(text: str) -> list[tuple[str, str]]:
    """(header without '>', sequence) per record."""
    out: list[tuple[str, list[str]]] = []
    for line in text.splitlines():
        if line.startswith(">"):
            out.append((line[1:].strip(), []))
        elif line.strip():
            if not out:
                raise ReferenceError("FASTA text does not start with a '>' header")
            out[-1][1].append(line.strip())
    return [(h, "".join(parts)) for h, parts in out]


def fetch_organelles(organelles: list[dict], get_text=None) -> list[dict]:
    """The decoy organelle genomes from NCBI nuccore, each checked against its registered accession and length."""
    get_text = get_text or _http_get_text
    out = []
    for o in organelles:
        if not o.get("decoy"):
            continue
        acc = o["accession"]
        if o.get("compartment") not in COMPARTMENTS:
            raise ReferenceError(f"organelle {acc}: compartment must be one of {COMPARTMENTS}")
        url = NCBI_EFETCH_FASTA + urllib.parse.quote(acc)
        records = parse_fasta_text(get_text(url))
        if len(records) != 1 or records[0][0].split()[0] != acc:
            raise ReferenceError(f"organelle {acc}: NCBI returned {[h.split()[0] for h, _ in records]}, not {acc}")
        header, seq = records[0]
        seq = seq.upper()
        if len(seq) != int(o["length"]):
            raise ReferenceError(f"organelle {acc}: {len(seq):,} bp, registered as {int(o['length']):,} bp")
        bad = set(seq) - _IUPAC
        if bad:
            raise ReferenceError(f"organelle {acc}: characters {sorted(bad)} are not nucleotide codes")
        out.append({"accession": acc, "compartment": o["compartment"], "header": header, "seq": seq,
                    "length": len(seq), "source_url": url})
    return out


def _fasta_lines(name_and_header: str, seq: str, width: int = 60) -> str:
    return f">{name_and_header}\n" + "".join(seq[i:i + width] + "\n" for i in range(0, len(seq), width))


def organelle_scaffold_rows(record: dict, sizes: dict[str, int]) -> list[tuple]:
    """BED rows for the organelle scaffolds registered for this assembly, checked against the genome.

    Fully organelle scaffolds are named by compartment (``chloroplast``); those
    only partly organelle-like by compartment plus ``_like``.
    """
    rows = []
    for key, suffix in (("organelle_scaffolds", ""), ("organelle_like_scaffolds", "_like")):
        for o in record.get(key) or []:
            name, comp = o["name"], o.get("compartment")
            if comp not in COMPARTMENTS:
                raise ReferenceError(f"{record['assembly_id']} {key} {name}: compartment must be one of {COMPARTMENTS}")
            if name not in sizes:
                raise ReferenceError(f"{record['assembly_id']} {key}: {name} is not a sequence in {GENOME_FASTA}")
            if sizes[name] != int(o["length"]):
                raise ReferenceError(f"{record['assembly_id']} {key}: {name} is {sizes[name]:,} bp in {GENOME_FASTA}, "
                                     f"registered as {int(o['length']):,} bp")
            rows.append((name, 0, sizes[name], comp + suffix, ".", "+"))
    return rows


def write_decoys(dest: Path, genome_names: set[str], decoys: list[dict]) -> list[dict]:
    """organelles.fna and alignment.fna (genome then organelles); their provenance entries."""
    clash = sorted(genome_names & {d["accession"] for d in decoys})
    if clash:
        raise ReferenceError(f"organelle sequence names {clash} are already sequence names in {GENOME_FASTA}")
    org = dest / ORGANELLES_FASTA
    org.write_text("".join(_fasta_lines(d["header"], d["seq"]) for d in decoys))

    aln = dest / ALIGNMENT_FASTA
    part = aln.with_name(aln.name + ".part")
    with open(part, "wb") as out:
        with open(dest / GENOME_FASTA, "rb") as fh:
            shutil.copyfileobj(fh, out, length=1 << 20)
            fh.seek(0, os.SEEK_END)
            if fh.tell():
                fh.seek(-1, os.SEEK_END)
                if fh.read(1) != b"\n":
                    out.write(b"\n")
        with open(org, "rb") as fh:
            shutil.copyfileobj(fh, out)
    part.replace(aln)
    return [
        {"file": ORGANELLES_FASTA, "sha256": sha256_file(org),
         "derived_from": [f"{d['accession']} ({d['source_url']})" for d in decoys]},
        {"file": ALIGNMENT_FASTA, "sha256": sha256_file(aln), "derived_from": [GENOME_FASTA, ORGANELLES_FASTA]},
    ]


# --- derived files -------------------------------------------------------------

def gtf_header(gtf_path: Path) -> dict[str, str]:
    """The ``#!key value`` lines NCBI writes at the top of a GTF."""
    header = {}
    with open(gtf_path) as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            if line.startswith("#!"):
                key, _, value = line[2:].strip().partition(" ")
                header[key] = value.strip()
    return header


def annotation_release_matches(registered: str | None, annotation_source: str | None) -> bool:
    """Whether the GTF's ``annotation-source`` names the registered release (ignoring the word RefSeq)."""
    if not registered or not annotation_source:
        return False

    def norm(text: str) -> str:
        return " ".join(w for w in text.split() if w.lower() != "refseq")

    return norm(registered) in norm(annotation_source)


_ATTR_RE = re.compile(r'(\S+) "([^"]*)"')
_GENEID_RE = re.compile(r"GeneID:(\d+)")


def _attrs(field: str) -> dict[str, str]:
    out = {}
    for k, v in _ATTR_RE.findall(field):
        if k == "db_xref":
            m = _GENEID_RE.search(v)
            if m:
                out["GeneID"] = m.group(1)
        else:
            out.setdefault(k, v)
    return out


def chrom_sizes(fasta: Path) -> list[tuple[str, int]]:
    """(sequence name, length) in FASTA order."""
    out, name, n = [], None, 0
    with open(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out.append((name, n))
                name, n = line[1:].split()[0], 0
            else:
                n += len(line.strip())
    if name is not None:
        out.append((name, n))
    return out


def build_features(gtf: Path, sizes: list[tuple[str, int]]) -> tuple[dict[str, list[tuple]], list[dict]]:
    """BED6 rows per feature class (sorted in FASTA order), and one gene_info row per gene."""
    length = dict(sizes)
    order = {c: i for i, (c, _) in enumerate(sizes)}
    genes, exons, info, seen = [], set(), [], set()
    unknown = set()
    with open(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("gene", "exon"):
                continue
            chrom, start0, end, strand = f[0], int(f[3]) - 1, int(f[4]), f[6]
            if chrom not in length:
                unknown.add(chrom)
                continue
            a = _attrs(f[8])
            gene = a.get("GeneID") or a.get("gene_id", "")
            if f[2] == "gene":
                genes.append((chrom, start0, end, gene, a.get("gene_biotype", "."), strand))
                if gene not in seen:
                    seen.add(gene)
                    info.append({"gene_id": gene, "symbol": a.get("gene") or a.get("gene_id", ""),
                                 "description": a.get("description", ""), "biotype": a.get("gene_biotype", ""),
                                 "chrom": chrom, "start": start0, "end": end, "strand": strand})
            else:
                exons.add((chrom, start0, end, gene, ".", strand))
    if unknown:
        raise ReferenceError(f"GTF names sequences absent from the genome: {sorted(unknown)[:5]}")

    def key(row):
        return (order[row[0]], row[1], row[2], row[3], row[5])

    return {"genes": sorted(genes, key=key), "exons": sorted(exons, key=key)}, info


def _gff3_attrs(field: str) -> dict[str, str]:
    out = {}
    for item in field.strip().strip(";").split(";"):
        key, sep, value = item.strip().partition("=")
        if sep:
            out.setdefault(key, urllib.parse.unquote(value))
    return out


_GFF3_EXON_PARTS = ("CDS", "five_prime_UTR", "three_prime_UTR")


def build_features_gff3(gff: Path, sizes: list[tuple[str, int]]) -> tuple[dict[str, list[tuple]], list[dict]]:
    """As build_features, from GFF3. A gene is named by its Name attribute, else its ID.

    Exons are assigned to genes by following Parent (exon -> transcript -> gene).
    A file with no `exon` lines (Phytozome's gene.gff3) gives its CDS and UTR
    segments instead.
    """
    length = dict(sizes)
    order = {c: i for i, (c, _) in enumerate(sizes)}
    gene_name: dict[str, str] = {}      # gene ID -> name used in the BED
    parent_gene: dict[str, str] = {}    # transcript ID -> gene ID
    genes, info, parts, unknown, has_exon = [], [], [], set(), False
    with open(gff) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            chrom, kind, start0, end, strand = f[0], f[2], int(f[3]) - 1, int(f[4]), f[6]
            if chrom not in length:
                unknown.add(chrom)
                continue
            a = _gff3_attrs(f[8])
            if kind == "gene":
                gid = a.get("ID", "")
                name = a.get("Name") or gid
                if gid in gene_name:
                    raise ReferenceError(f"GFF3 has two genes with ID {gid!r}")
                gene_name[gid] = name
                genes.append((chrom, start0, end, name, ".", strand))
                info.append({"gene_id": name, "symbol": name, "description": a.get("Note", ""), "biotype": "",
                             "chrom": chrom, "start": start0, "end": end, "strand": strand})
            elif kind == "exon" or kind in _GFF3_EXON_PARTS:
                has_exon = has_exon or kind == "exon"
                for parent in a.get("Parent", "").split(","):
                    parts.append((kind, chrom, start0, end, strand, parent))
            elif a.get("ID") and a.get("Parent"):
                parent_gene[a["ID"]] = a["Parent"].split(",")[0]
    if unknown:
        raise ReferenceError(f"GFF3 names sequences absent from the genome: {sorted(unknown)[:5]}")
    if len(set(gene_name.values())) != len(gene_name):
        raise ReferenceError("GFF3 gene names are not unique; they cannot name rows of genes.bed")

    exons, orphans = set(), 0
    for kind, chrom, start0, end, strand, parent in parts:
        if has_exon != (kind == "exon"):
            continue
        gid = parent if parent in gene_name else parent_gene.get(parent, "")
        if gid not in gene_name:
            orphans += 1
            continue
        exons.add((chrom, start0, end, gene_name[gid], ".", strand))
    if orphans:
        raise ReferenceError(f"GFF3 has {orphans} exon or CDS line(s) whose Parent does not lead to a gene")

    def key(row):
        return (order[row[0]], row[1], row[2], row[3], row[5])

    return {"genes": sorted(genes, key=key), "exons": sorted(exons, key=key)}, info


def write_bed(rows: list[tuple], path: Path) -> None:
    with open(path, "w") as fh:
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")


def write_gene_info(rows: list[dict], path: Path) -> None:
    with open(path, "w") as fh:
        fh.write("\t".join(GENE_INFO_COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]).replace("\t", " ") for c in GENE_INFO_COLUMNS) + "\n")


def data_use_text(record: dict) -> str | None:
    """The terms an assembly came under, for a notice kept beside the files; None when none are registered.

    Bundles are copied to gannet's public web directory, so the notice says where the
    data came from and what its source asks of anyone using it (docs/data_use.md).
    """
    terms = record.get("licence") or record.get("data_policy")
    if not (terms or record.get("acknowledgment") or record.get("cite")):
        return None
    where = record.get("portal") or (f"https://doi.org/{record['doi']}" if record.get("doi") else None) \
        or record.get("ncbi_assembly_accession")
    lines = [f"{record['assembly_id']} ({record.get('species', 'species not registered')})",
             "", "This is a copy. Get the data from its source and follow the source's terms.", "",
             f"Source: {where}"]
    if record.get("doi"):
        lines.append(f"DOI: {record['doi']}")
    if terms:
        lines.append(f"Terms: {terms}")
    if record.get("cite"):
        lines.append(f"Cite: {record['cite']}")
    if record.get("acknowledgment"):
        lines += ["", "Acknowledgment to include in publications:", record["acknowledgment"]]
    return "\n".join(lines) + "\n"


# --- plan, fetch, check ----------------------------------------------------------

def _plan_ncbi(record: dict, get_text) -> dict:
    accession = record["ncbi_assembly_accession"]
    parent = accession_dir_url(accession)
    folder = find_assembly_folder(get_text(parent), accession)
    base = f"{parent}{folder}/"
    listing = get_text(f"{base}md5checksums.txt")
    md5s = parse_md5_listing(listing)
    files = []
    for suffix, local in {**GENOME_FILE, **(ANNOTATION_FILE if annotated(record) else {})}.items():
        remote = f"{folder}{suffix}"
        if remote not in md5s:
            raise ReferenceError(f"{remote} is not listed in {base}md5checksums.txt")
        files.append({"remote": remote, "url": f"{base}{remote}", "md5": md5s[remote], "local": local,
                      "unpack": True})
    return {"base_url": base, "files": files, "md5_listing": listing}


def _wanted_registry_files(record: dict) -> list[tuple[dict, str, bool]]:
    """(registered file, name in the bundle, whether to gunzip it) for a Figshare or JGI assembly."""
    genome = registered_file(record, ("genome",))
    if genome is None:
        raise ReferenceError(f"{record['assembly_id']}: no file with `role: genome` is registered in {ASSEMBLIES}")
    wanted = [(genome, "genomic.fna", True)]
    annotation = registered_file(record, ANNOTATION_ROLES)
    if annotation is not None:
        wanted.append((annotation, "genomic.gff3", True))
    for role in EXTRA_ROLES:
        extra = registered_file(record, (role,))
        if extra is not None:
            wanted.append((extra, extra["name"], False))
    return wanted


def _agree(record: dict, reg: dict, host_md5: str | None, host_bytes, where: str) -> None:
    """The host's listing must describe the file the registry describes."""
    if host_md5 != reg["md5"] or (host_bytes is not None and int(host_bytes) != int(reg["bytes"])):
        raise ReferenceError(
            f"{record['assembly_id']}: {reg['name']} at {where} is now {host_bytes} bytes, MD5 {host_md5}; "
            f"{ASSEMBLIES} registers {reg['bytes']} bytes, MD5 {reg['md5']}. The file was replaced upstream: "
            "check what changed, then update the registry.")


def _plan_figshare(record: dict, get_text) -> dict:
    m = re.search(r"figshare\.(\d+)", record.get("doi") or "")
    if not m:
        raise ReferenceError(f"{record['assembly_id']}: `doi` does not name a Figshare article: {record.get('doi')!r}")
    api = f"{FIGSHARE_API}/{m.group(1)}"
    hosted = {f["name"]: f for f in json.loads(get_text(api)).get("files", [])}
    files = []
    for reg, local, unpack in _wanted_registry_files(record):
        if reg["name"] not in hosted:
            raise ReferenceError(f"{reg['name']} is not in Figshare article {m.group(1)} ({api})")
        h = hosted[reg["name"]]
        _agree(record, reg, h.get("computed_md5"), h.get("size"), "Figshare")
        files.append({"remote": reg["name"], "url": h["download_url"], "md5": reg["md5"], "local": local,
                      "unpack": unpack})
    return {"base_url": api, "files": files}


def _plan_jgi(record: dict, get_text) -> dict:
    genome_id, organism = record.get("phytozome_genome_id"), record.get("jgi_organism")
    if not genome_id or not organism:
        raise ReferenceError(f"{record['assembly_id']}: `phytozome_genome_id` and `jgi_organism` are both needed")
    api = f"{JGI_FILE_LIST}?{urllib.parse.urlencode({'organism': organism, 'api_version': 2})}"
    groups = [o for o in json.loads(get_text(api)).get("organisms", []) if o.get("agg_id") == genome_id]
    if len(groups) != 1:
        raise ReferenceError(f"expected one Phytozome genome {genome_id} in JGI's list for {organism}, "
                             f"found {len(groups)} ({api})")
    hosted = {f["file_name"]: f for f in groups[0].get("files", [])}
    files = []
    for reg, local, unpack in _wanted_registry_files(record):
        if reg["name"] not in hosted:
            raise ReferenceError(f"{reg['name']} is not in JGI's list for Phytozome genome {genome_id} ({api})")
        h = hosted[reg["name"]]
        _agree(record, reg, h.get("md5sum"), h.get("file_size"), "JGI")
        entry = {"remote": reg["name"], "md5": reg["md5"], "local": local, "unpack": unpack}
        if record.get("public_mirror"):
            # Same file names, no login. What arrives is still held to the MD5 JGI's own list gives.
            entry["url"] = f"{record['public_mirror'].rstrip('/')}/{urllib.parse.quote(reg['name'])}"
        else:
            entry.update(url=f"{JGI_DOWNLOAD}/{h['_id']}/", needs_token=True, status=h.get("file_status", ""))
        files.append(entry)
    return {"base_url": api, "files": files}


def plan_bundle(repo: Path, assembly: str | None = None, *, get_text=_http_get_text) -> dict:
    """What would be fetched, reading only the host's listing. Downloads nothing and needs no login."""
    record = resolve_assembly(repo, assembly)
    source = source_of(record)
    plan = {"ncbi": _plan_ncbi, "figshare": _plan_figshare, "jgi_phytozome": _plan_jgi}[source](record, get_text)
    return {"assembly": record, "source": source, **plan}


def jgi_headers(environ=os.environ) -> dict[str, str] | None:
    """The Authorization header for JGI downloads, from ZOSTERA_JGI_TOKEN; None when it is not set."""
    token = (environ.get(JGI_TOKEN_ENV) or "").strip()
    if not token:
        return None
    return {"Authorization": token if token.lower().startswith("bearer ") else f"Bearer {token}"}


def _need_token(record: dict, f: dict, dest: Path) -> ReferenceError:
    return ReferenceError(
        f"{f['remote']} is at JGI, which needs a login to download. Either set {JGI_TOKEN_ENV} to your JGI API "
        f"token and re-run, or download the file in a browser from {record.get('portal', 'the JGI data portal')} "
        f"and put it at {dest / f['remote']}; a file there with MD5 {f['md5']} is used as it is.")


def fetch_bundle(repo: Path, assembly: str | None = None, *, dest: Path | None = None,
                 get_text=_http_get_text, download=_http_download, environ=os.environ,
                 today: str | None = None, log=lambda msg: None) -> dict:
    """Download, verify, derive and record a bundle. Returns the provenance dict.

    Compressed files already present with the host's MD5 are reused, so a
    re-run downloads only what is missing, and a file fetched by hand is
    accepted. Files the workflow added are left alone.
    """
    plan = plan_bundle(repo, assembly, get_text=get_text)
    record, source = plan["assembly"], plan["source"]
    dest = Path(dest) if dest else default_bundle_dir(repo, bundle_name(record))
    dest.mkdir(parents=True, exist_ok=True)
    md5_path = dest / "md5checksums.txt"
    if "md5_listing" in plan:
        md5_path.write_text(plan["md5_listing"])

    files = []
    for f in plan["files"]:
        gz = dest / f["remote"]
        if gz.exists() and md5_file(gz) == f["md5"]:
            log(f"reuse    {f['remote']} (MD5 matches the host's)")
        else:
            headers = None
            if f.get("needs_token"):
                if f.get("status") and f["status"] != "RESTORED":
                    raise ReferenceError(f"{f['remote']}: JGI lists it as {f['status']}, not RESTORED; request it "
                                         f"from {record.get('portal', 'the JGI data portal')} first.")
                headers = jgi_headers(environ)
                if headers is None:
                    raise _need_token(record, f, dest)
            log(f"download {f['url']}")
            download(f["url"], gz, **({"headers": headers} if headers else {}))
        got = md5_file(gz)
        if got != f["md5"]:
            gz.unlink(missing_ok=True)
            raise ReferenceError(f"{f['remote']}: MD5 {got} does not match the host's {f['md5']}; deleted, re-run")
        entry = {"source_file": f["remote"], "source_url": f["url"], "source_md5": f["md5"],
                 "source_sha256": sha256_file(gz)}
        if f["unpack"]:
            local = dest / f["local"]
            log(f"unpack   {f['local']}")
            _decompress(gz, local)
            files.append({"file": f["local"], "sha256": sha256_file(local), **entry})
        else:
            files.append({"file": f["local"], **entry, "sha256": entry["source_sha256"]})

    log("derive   chrom.sizes")
    sizes = chrom_sizes(dest / "genomic.fna")
    (dest / "chrom.sizes").write_text("".join(f"{c}\t{n}\n" for c, n in sizes))
    files.append({"file": "chrom.sizes", "sha256": sha256_file(dest / "chrom.sizes"), "derived_from": "genomic.fna"})

    notice = data_use_text(record)
    if notice is not None:
        (dest / DATA_USE_NAME).write_text(notice)
        files.append({"file": DATA_USE_NAME, "sha256": sha256_file(dest / DATA_USE_NAME),
                      "derived_from": str(ASSEMBLIES)})

    feature_counts, header, annotation_format = {}, {}, None
    if annotated(record):
        annotation_format = "gtf" if source == "ncbi" else "gff3"
        annotation = f"genomic.{annotation_format}"
        log("derive   features/ and gene_info.tsv")
        build = build_features if annotation_format == "gtf" else build_features_gff3
        features, info = build(dest / annotation, sizes)
        (dest / "features").mkdir(exist_ok=True)
        for name, rows in features.items():
            path = dest / "features" / f"{name}.bed"
            write_bed(rows, path)
            feature_counts[name] = len(rows)
            files.append({"file": f"features/{name}.bed", "sha256": sha256_file(path), "derived_from": annotation})
        write_gene_info(info, dest / "gene_info.tsv")
        files.append({"file": "gene_info.tsv", "sha256": sha256_file(dest / "gene_info.tsv"),
                      "derived_from": annotation})
        if annotation_format == "gtf":
            header = gtf_header(dest / annotation)

    decoys = []
    if record.get("organelle_decoys"):
        decoys = fetch_organelles(load_organelles(repo), get_text)
        if not decoys:
            raise ReferenceError(f"{record['assembly_id']} asks for organelle decoys, but no organelle in "
                                 f"{ASSEMBLIES} is marked `decoy: true`")
        log(f"derive   {ORGANELLES_FASTA} and {ALIGNMENT_FASTA} (+ {', '.join(d['accession'] for d in decoys)})")
        files.extend(write_decoys(dest, {c for c, _ in sizes}, decoys))
    organelle_rows = organelle_scaffold_rows(record, dict(sizes))
    organelle_rows += [(d["accession"], 0, d["length"], d["compartment"], ".", "+") for d in decoys]
    if organelle_rows:
        log("derive   features/organelles.bed")
        (dest / "features").mkdir(exist_ok=True)
        bed = dest / "features" / "organelles.bed"
        write_bed(organelle_rows, bed)
        files.append({"file": "features/organelles.bed", "sha256": sha256_file(bed),
                      "derived_from": [str(ASSEMBLIES)] + ([ORGANELLES_FASTA] if decoys else [])})

    ncbi_refseq = source == "ncbi" and annotated(record)
    provenance = {
        "bundle": dest.name,
        "bundler": "zostera fetch-reference (src/zostera/reference.py)",
        "bundler_version": BUNDLER_VERSION,
        "date_generated": today or date.today().isoformat(),
        "assembly_id": record["assembly_id"],
        "species": record.get("species"),
        "ncbi_taxid": record.get("ncbi_taxid"),
        "source": source,
        "ncbi_assembly_accession": record.get("ncbi_assembly_accession"),
        "doi": record.get("doi"),
        "licence": record.get("licence") or record.get("data_policy"),
        "acknowledgment": record.get("acknowledgment"),
        "cite": record.get("cite"),
        "annotated": annotated(record),
        "annotation_format": annotation_format,
        "registered_annotation_release": record.get("annotation_release"),
        "gtf_header": header,
        "annotation_release_matches_registry": (annotation_release_matches(
            record.get("annotation_release"), header.get("annotation-source")) if ncbi_refseq else None),
        "source_base_url": plan["base_url"],
        "md5checksums_sha256": sha256_file(md5_path) if "md5_listing" in plan else None,
        "sequences": len(sizes),
        "genome_length": sum(n for _, n in sizes),
        "feature_counts": feature_counts,
        "feature_rules": FEATURE_RULES[annotation_format] if annotation_format else {},
        "alignment_fasta": ALIGNMENT_FASTA if decoys else GENOME_FASTA,
        "organelle_decoys": [{k: d[k] for k in ("accession", "compartment", "length", "header", "source_url")}
                             for d in decoys],
        "organelle_sequences": [{"name": r[0], "length": r[2], "compartment": r[3]} for r in organelle_rows],
        "files": files,
        "not_included": "faidx, bwa-mem2 index, mappability, BUSCO single-copy genes and window tracks "
                        "(built on alignment_fasta by workflows/reference).",
    }
    (dest / PROVENANCE_NAME).write_text(json.dumps(provenance, indent=2, sort_keys=True) + "\n")
    return provenance


def check_bundle(dest: Path) -> list[str]:
    """Problems with an existing bundle: missing files, checksum drift, wrong release. Empty = OK."""
    dest = Path(dest)
    prov_path = dest / PROVENANCE_NAME
    if not prov_path.exists():
        return [f"{prov_path} is missing; fetch the bundle with `zostera fetch-reference`"]
    provenance = json.loads(prov_path.read_text())
    problems = []
    for entry in provenance["files"]:
        path = dest / entry["file"]
        if not path.exists():
            problems.append(f"{entry['file']}: missing")
        elif sha256_file(path) != entry["sha256"]:
            problems.append(f"{entry['file']}: SHA-256 differs from {PROVENANCE_NAME}")
    if provenance.get("annotation_release_matches_registry") is False:
        problems.append(f"GTF annotation-source {provenance.get('gtf_header', {}).get('annotation-source')!r} "
                        f"does not name the registered release {provenance.get('registered_annotation_release')!r}")
    return problems
