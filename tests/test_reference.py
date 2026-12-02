"""Offline tests for `zostera fetch-reference` (src/zostera/reference.py)."""
from __future__ import annotations

import gzip
import hashlib
import json
import urllib.request
from pathlib import Path

import pytest
import yaml

from zostera.reference import (
    JGI_DOWNLOAD,
    ReferenceError,
    _AuthStaysOnHost,
    accession_dir_url,
    build_features_gff3,
    bundle_name,
    check_bundle,
    fetch_bundle,
    jgi_headers,
    plan_bundle,
    resolve_assembly,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
FASTA = ">chr1 test\nACGTACGTAC\nGT\n>chr2\nNNNNACGT\n"
GTF = ("#gtf-version 2.2\n#!annotation-source NCBI RefSeq GCF_000000001.1-RS_2026_11\n"
       'chr1\tGnomon\tgene\t2\t9\t.\t+\t.\tgene_id "G1"; db_xref "GeneID:11"; gene "abc1"; description "ABC one"; gene_biotype "protein_coding";\n'
       'chr1\tGnomon\texon\t2\t5\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; db_xref "GeneID:11";\n'
       'chr1\tGnomon\texon\t2\t5\t.\t+\t.\tgene_id "G1"; transcript_id "T2"; db_xref "GeneID:11";\n'
       'chr2\tGnomon\tgene\t1\t4\t.\t-\t.\tgene_id "G2"; db_xref "GeneID:22"; gene_biotype "lncRNA";\n')
# Two transcripts sharing an exon; Phytozome-style ID with a Name, Helixer-style ID alone.
GFF3 = ("##gff-version 3\n"
        "chr1\tphytozome\tgene\t2\t9\t.\t+\t.\tID=Zosma01g00010.v3.1;Name=Zosma01g00010\n"
        "chr1\tphytozome\tmRNA\t2\t9\t.\t+\t.\tID=Zosma01g00010.1.v3.1;Parent=Zosma01g00010.v3.1\n"
        "chr1\tphytozome\texon\t2\t5\t.\t+\t.\tID=e1;Parent=Zosma01g00010.1.v3.1\n"
        "chr1\tphytozome\tCDS\t3\t5\t.\t+\t0\tID=c1;Parent=Zosma01g00010.1.v3.1\n"
        "chr1\tphytozome\tmRNA\t2\t9\t.\t+\t.\tID=Zosma01g00010.2.v3.1;Parent=Zosma01g00010.v3.1\n"
        "chr1\tphytozome\texon\t2\t5\t.\t+\t.\tID=e2;Parent=Zosma01g00010.2.v3.1\n"
        "chr1\tphytozome\texon\t8\t9\t.\t+\t.\tID=e3;Parent=Zosma01g00010.2.v3.1\n"
        "chr2\thelixer\tgene\t1\t4\t.\t-\t.\tID=g2\n"
        "chr2\thelixer\tmRNA\t1\t4\t.\t-\t.\tID=g2.1;Parent=g2\n"
        "chr2\thelixer\texon\t1\t4\t.\t-\t.\tID=g2.1.exon1;Parent=g2.1\n")


def _gz(text: str) -> bytes:
    return gzip.compress(text.encode(), mtime=0)


def _md5(blob: bytes) -> str:
    return hashlib.md5(blob).hexdigest()


def _reg(role: str, name: str, blob: bytes, **extra) -> dict:
    return {"role": role, "name": name, "bytes": len(blob), "md5": _md5(blob), **extra}


BLOBS = {
    "Zfig.v1.genome.fasta.gz": _gz(FASTA), "Zfig.v1.gff3.gz": _gz(GFF3),
    "Zjgi_v2.0.fa.gz": _gz(FASTA), "Zjgi_v3.1.gene.gff3.gz": _gz(GFF3.replace("\texon\t", "\tfive_prime_UTR\t")),
    "Zjgi_v3.1.gene_exons.gff3.gz": _gz(GFF3), "Zjgi_v3.1.readme.txt": b"read me\n",
}


@pytest.fixture
def repo(tmp_path):
    r = tmp_path / "repo"
    (r / "data" / "reference").mkdir(parents=True)
    assemblies = [
        {"assembly_id": "REFSEQ", "ncbi_assembly_accession": "GCF_000000001.1", "source": "ncbi",
         "annotation_release": "GCF_000000001.1-RS_2026_11", "default": False},
        {"assembly_id": "GENBANK", "ncbi_assembly_accession": "GCA_000000002.1", "default": False},
        {"assembly_id": "FIG", "source": "figshare", "doi": "10.6084/m9.figshare.123.v1", "licence": "CC BY 4.0",
         "default": False, "files": [_reg("genome", "Zfig.v1.genome.fasta.gz", BLOBS["Zfig.v1.genome.fasta.gz"]),
                                     _reg("genes_gff3", "Zfig.v1.gff3.gz", BLOBS["Zfig.v1.gff3.gz"])]},
        {"assembly_id": "JGI", "source": "jgi_phytozome", "phytozome_genome_id": 668, "jgi_organism": "Zmarina",
         "portal": "https://portal.example/", "default": True,
         "files": [_reg("genome", "Zjgi_v2.0.fa.gz", BLOBS["Zjgi_v2.0.fa.gz"]),
                   _reg("genes_gff3", "Zjgi_v3.1.gene.gff3.gz", BLOBS["Zjgi_v3.1.gene.gff3.gz"]),
                   _reg("gene_exons_gff3", "Zjgi_v3.1.gene_exons.gff3.gz", BLOBS["Zjgi_v3.1.gene_exons.gff3.gz"]),
                   _reg("readme", "Zjgi_v3.1.readme.txt", BLOBS["Zjgi_v3.1.readme.txt"]),
                   _reg("proteins_primary", "ignored.fa.gz", b"x")]},
    ]
    (r / "data" / "reference" / "genome_assemblies.yaml").write_text(yaml.safe_dump({"assemblies": assemblies}))
    return r


class FakeNCBI:
    def __init__(self, folder: str, files: dict[str, str]):
        self.parent = accession_dir_url(folder.split("_")[0] + "_" + folder.split("_")[1])
        self.base = f"{self.parent}{folder}/"
        self.blobs = {f"{folder}{suffix}": gzip.compress(text.encode()) for suffix, text in files.items()}
        self.listing = f'<a href="{folder}/">{folder}/</a>'
        self.downloads = []

    def md5s(self, corrupt: str | None = None) -> str:
        return "".join(f"{'0' * 32 if n == corrupt else _md5(b)}  ./{n}\n"
                       for n, b in self.blobs.items()) + "abc  ./other.txt\n"

    def get_text(self, url, corrupt=None):
        if url == self.parent:
            return self.listing
        assert url == f"{self.base}md5checksums.txt", url
        return self.md5s(corrupt)

    def download(self, url, dest):
        self.downloads.append(url)
        Path(dest).write_bytes(self.blobs[url.rsplit("/", 1)[-1]])


class FakeHosts:
    """Figshare's article API and JGI's file list and download endpoint."""

    def __init__(self):
        self.blobs = dict(BLOBS)
        self.status = "RESTORED"
        self.downloads: list[tuple[str, dict | None]] = []

    def get_text(self, url):
        if url == "https://api.figshare.com/v2/articles/123":
            return json.dumps({"files": [
                {"name": n, "size": len(b), "computed_md5": _md5(b), "download_url": f"https://ndownloader.example/{n}"}
                for n, b in self.blobs.items() if n.startswith("Zfig")]})
        assert url.startswith("https://files.jgi.doe.gov/phytozome_file_list/?") and "organism=Zmarina" in url, url
        files = [{"file_name": n, "file_size": len(b), "md5sum": _md5(b), "file_status": self.status, "_id": f"id-{n}"}
                 for n, b in self.blobs.items() if n.startswith("Zjgi")]
        return json.dumps({"organisms": [{"agg_id": 668, "files": files}, {"agg_id": 324, "files": []}]})

    def download(self, url, dest, headers=None):
        self.downloads.append((url, headers))
        name = url.rstrip("/").rsplit("/", 1)[-1].removeprefix("id-")
        Path(dest).write_bytes(self.blobs[name])


# --- registry ------------------------------------------------------------------

def test_resolve_default_and_by_id(repo):
    assert resolve_assembly(repo)["assembly_id"] == "JGI"
    assert resolve_assembly(repo, "GCA_000000002.1")["assembly_id"] == "GENBANK"
    assert bundle_name(resolve_assembly(repo, "GENBANK")) == "GCA_000000002.1"
    assert bundle_name(resolve_assembly(repo, "FIG")) == "FIG"
    with pytest.raises(ReferenceError):
        resolve_assembly(repo, "nope")


def test_real_registry_is_usable():
    """Every registered assembly names a known source and the files that source needs."""
    from zostera.reference import SOURCES, _wanted_registry_files, load_assemblies

    assemblies = load_assemblies(REPO_ROOT)
    assert [a["assembly_id"] for a in assemblies if a.get("default")] == ["Zmarina_668_v3.1"]
    for a in assemblies:
        assert a.get("source", "ncbi") in SOURCES
        if a["source"] == "ncbi":
            accession_dir_url(a["ncbi_assembly_accession"])
        else:
            wanted = [local for _, local, _ in _wanted_registry_files(a)]
            assert wanted[:2] == ["genomic.fna", "genomic.gff3"], a["assembly_id"]
    jgi = resolve_assembly(REPO_ROOT)
    from zostera.reference import data_use_text
    notice = data_use_text(jgi)
    assert "US Department of Energy Joint Genome Institute" in notice and "Unrestricted" in notice
    assert all(data_use_text(a) for a in assemblies if a["source"] != "ncbi" or a.get("data_policy"))
    assert [f["name"] for f, _, _ in _wanted_registry_files(jgi)][:2] == [
        "Zmarina_668_v2.0.fa.gz", "Zmarina_668_v3.1.gene_exons.gff3.gz"]


# --- NCBI (as in herring) --------------------------------------------------------

def test_fetch_refseq_bundle(repo, tmp_path):
    ncbi = FakeNCBI("GCF_000000001.1_Test", {"_genomic.fna.gz": FASTA, "_genomic.gtf.gz": GTF})
    dest = tmp_path / "bundle"
    prov = fetch_bundle(repo, "REFSEQ", dest=dest, get_text=ncbi.get_text, download=ncbi.download, today="2026-12-01")
    assert (dest / "chrom.sizes").read_text() == "chr1\t12\nchr2\t8\n"
    assert (dest / "features" / "genes.bed").read_text() == (
        "chr1\t1\t9\t11\tprotein_coding\t+\nchr2\t0\t4\t22\tlncRNA\t-\n")
    assert (dest / "features" / "exons.bed").read_text() == "chr1\t1\t5\t11\t.\t+\n"   # de-duplicated
    assert "11\tabc1\tABC one\tprotein_coding\tchr1\t1\t9\t+" in (dest / "gene_info.tsv").read_text()
    assert prov["annotation_release_matches_registry"] is True and prov["annotation_format"] == "gtf"
    assert prov["feature_counts"] == {"genes": 2, "exons": 1}
    assert check_bundle(dest) == []

    ncbi.downloads.clear()
    fetch_bundle(repo, "REFSEQ", dest=dest, get_text=ncbi.get_text, download=ncbi.download)
    assert ncbi.downloads == []

    (dest / "features" / "genes.bed").write_text("changed\n")
    assert check_bundle(dest) == ["features/genes.bed: SHA-256 differs from reference_provenance.json"]


def test_genbank_assembly_is_genome_only(repo, tmp_path):
    ncbi = FakeNCBI("GCA_000000002.1_Test", {"_genomic.fna.gz": FASTA})
    plan = plan_bundle(repo, "GENBANK", get_text=ncbi.get_text)
    assert plan["source"] == "ncbi" and [f["local"] for f in plan["files"]] == ["genomic.fna"]
    dest = tmp_path / "gb"
    prov = fetch_bundle(repo, "GENBANK", dest=dest, get_text=ncbi.get_text, download=ncbi.download)
    assert not prov["annotated"] and prov["annotation_release_matches_registry"] is None
    assert not (dest / "features").exists()
    assert check_bundle(dest) == []


def test_bad_md5_is_deleted_and_raises(repo, tmp_path):
    ncbi = FakeNCBI("GCF_000000001.1_Test", {"_genomic.fna.gz": FASTA, "_genomic.gtf.gz": GTF})

    def get_text(url):
        return ncbi.get_text(url, corrupt="GCF_000000001.1_Test_genomic.fna.gz")

    with pytest.raises(ReferenceError, match="does not match the host's"):
        fetch_bundle(repo, "REFSEQ", dest=tmp_path / "b", get_text=get_text, download=ncbi.download)
    assert not (tmp_path / "b" / "GCF_000000001.1_Test_genomic.fna.gz").exists()


def test_release_mismatch_is_reported(repo, tmp_path):
    ncbi = FakeNCBI("GCF_000000001.1_Test", {"_genomic.fna.gz": FASTA,
                                             "_genomic.gtf.gz": GTF.replace("RS_2026_11", "RS_2027_01")})
    dest = tmp_path / "b"
    prov = fetch_bundle(repo, "REFSEQ", dest=dest, get_text=ncbi.get_text, download=ncbi.download)
    assert prov["annotation_release_matches_registry"] is False
    assert any("does not name the registered release" in p for p in check_bundle(dest))


# --- GFF3 ------------------------------------------------------------------------

def test_gff3_features(tmp_path):
    gff = tmp_path / "a.gff3"
    gff.write_text(GFF3)
    features, info = build_features_gff3(gff, [("chr1", 12), ("chr2", 8)])
    assert features["genes"] == [("chr1", 1, 9, "Zosma01g00010", ".", "+"), ("chr2", 0, 4, "g2", ".", "-")]
    # The exon shared by two transcripts appears once; CDS lines are ignored when exon lines exist.
    assert features["exons"] == [("chr1", 1, 5, "Zosma01g00010", ".", "+"), ("chr1", 7, 9, "Zosma01g00010", ".", "+"),
                                 ("chr2", 0, 4, "g2", ".", "-")]
    assert [r["gene_id"] for r in info] == ["Zosma01g00010", "g2"]


def test_gff3_without_exon_lines_uses_cds_and_utr(tmp_path):
    gff = tmp_path / "a.gff3"
    gff.write_text(GFF3.replace("\texon\t", "\tthree_prime_UTR\t"))
    features, _ = build_features_gff3(gff, [("chr1", 12), ("chr2", 8)])
    assert ("chr1", 2, 5, "Zosma01g00010", ".", "+") in features["exons"]      # the CDS
    assert ("chr1", 1, 5, "Zosma01g00010", ".", "+") in features["exons"]      # the UTR


def test_gff3_problems_are_errors(tmp_path):
    gff = tmp_path / "a.gff3"
    gff.write_text(GFF3.replace("Parent=g2.1\n", "Parent=nobody\n"))
    with pytest.raises(ReferenceError, match="does not lead to a gene"):
        build_features_gff3(gff, [("chr1", 12), ("chr2", 8)])
    gff.write_text(GFF3)
    with pytest.raises(ReferenceError, match="absent from the genome"):
        build_features_gff3(gff, [("chr1", 12)])


# --- Figshare --------------------------------------------------------------------

def test_fetch_figshare_bundle(repo, tmp_path):
    hosts = FakeHosts()
    plan = plan_bundle(repo, "FIG", get_text=hosts.get_text)
    assert [(f["local"], f["url"]) for f in plan["files"]] == [
        ("genomic.fna", "https://ndownloader.example/Zfig.v1.genome.fasta.gz"),
        ("genomic.gff3", "https://ndownloader.example/Zfig.v1.gff3.gz")]
    dest = tmp_path / "fig"
    prov = fetch_bundle(repo, "FIG", dest=dest, get_text=hosts.get_text, download=hosts.download, environ={})
    assert all(headers is None for _, headers in hosts.downloads)
    assert (dest / "genomic.fna").read_text() == FASTA and (dest / "genomic.gff3").read_text() == GFF3
    assert prov["source"] == "figshare" and prov["annotation_format"] == "gff3" and prov["licence"] == "CC BY 4.0"
    assert prov["feature_counts"] == {"genes": 2, "exons": 3}
    assert not (dest / "md5checksums.txt").exists()
    notice = (dest / "DATA_USE.txt").read_text()
    assert "Terms: CC BY 4.0" in notice and "https://doi.org/10.6084/m9.figshare.123.v1" in notice
    assert check_bundle(dest) == []


def test_file_replaced_upstream_stops_the_fetch(repo, tmp_path):
    hosts = FakeHosts()
    hosts.blobs["Zfig.v1.genome.fasta.gz"] = _gz(FASTA + ">chr3\nA\n")
    with pytest.raises(ReferenceError, match="replaced upstream"):
        fetch_bundle(repo, "FIG", dest=tmp_path / "fig", get_text=hosts.get_text, download=hosts.download)
    assert hosts.downloads == []
    del hosts.blobs["Zfig.v1.genome.fasta.gz"]
    with pytest.raises(ReferenceError, match="is not in Figshare article 123"):
        plan_bundle(repo, "FIG", get_text=hosts.get_text)


# --- JGI -------------------------------------------------------------------------

def test_jgi_plan_needs_no_token(repo):
    plan = plan_bundle(repo, get_text=FakeHosts().get_text)
    assert [(f["local"], f["unpack"]) for f in plan["files"]] == [
        ("genomic.fna", True), ("genomic.gff3", True), ("Zjgi_v3.1.readme.txt", False)]
    assert plan["files"][1]["remote"] == "Zjgi_v3.1.gene_exons.gff3.gz"     # preferred over gene.gff3
    assert plan["files"][0]["url"] == f"{JGI_DOWNLOAD}/id-Zjgi_v2.0.fa.gz/"
    assert all(f["needs_token"] and f["status"] == "RESTORED" for f in plan["files"])


def test_jgi_fetch_sends_the_token(repo, tmp_path):
    hosts = FakeHosts()
    dest = tmp_path / "jgi"
    prov = fetch_bundle(repo, dest=dest, get_text=hosts.get_text, download=hosts.download,
                        environ={"ZOSTERA_JGI_TOKEN": "abc"})
    assert len(hosts.downloads) == 3
    assert all(headers == {"Authorization": "Bearer abc"} for _, headers in hosts.downloads)
    assert (dest / "Zjgi_v3.1.readme.txt").read_text() == "read me\n"
    assert prov["source"] == "jgi_phytozome" and prov["feature_counts"] == {"genes": 2, "exons": 3}
    assert "abc" not in (dest / "reference_provenance.json").read_text()
    assert not (dest / "DATA_USE.txt").exists()       # nothing registered for this fixture
    assert check_bundle(dest) == []


def test_jgi_without_token_explains_and_accepts_files_put_there_by_hand(repo, tmp_path):
    hosts = FakeHosts()
    dest = tmp_path / "jgi"
    with pytest.raises(ReferenceError, match="ZOSTERA_JGI_TOKEN") as err:
        fetch_bundle(repo, dest=dest, get_text=hosts.get_text, download=hosts.download, environ={})
    assert "https://portal.example/" in str(err.value) and str(dest / "Zjgi_v2.0.fa.gz") in str(err.value)
    assert hosts.downloads == []

    for name in ("Zjgi_v2.0.fa.gz", "Zjgi_v3.1.gene_exons.gff3.gz", "Zjgi_v3.1.readme.txt"):
        (dest / name).write_bytes(BLOBS[name])
    prov = fetch_bundle(repo, dest=dest, get_text=hosts.get_text, download=hosts.download, environ={})
    assert hosts.downloads == [] and prov["genome_length"] == 20

    (dest / "Zjgi_v2.0.fa.gz").write_bytes(b"not the file")     # a wrong file is not accepted
    with pytest.raises(ReferenceError, match="ZOSTERA_JGI_TOKEN"):
        fetch_bundle(repo, dest=dest, get_text=hosts.get_text, download=hosts.download, environ={})


def test_jgi_purged_file_is_not_requested(repo, tmp_path):
    hosts = FakeHosts()
    hosts.status = "PURGED"
    with pytest.raises(ReferenceError, match="PURGED, not RESTORED"):
        fetch_bundle(repo, dest=tmp_path / "jgi", get_text=hosts.get_text, download=hosts.download,
                     environ={"ZOSTERA_JGI_TOKEN": "abc"})
    assert hosts.downloads == []


def test_jgi_public_mirror_needs_no_token(repo, tmp_path):
    path = repo / "data" / "reference" / "genome_assemblies.yaml"
    registry = yaml.safe_load(path.read_text())
    next(a for a in registry["assemblies"] if a["assembly_id"] == "JGI")["public_mirror"] = "https://mirror.example/Z"
    path.write_text(yaml.safe_dump(registry))

    class Mirror(FakeHosts):
        def download(self, url, dest, headers=None):
            self.downloads.append((url, headers))
            Path(dest).write_bytes(self.blobs[url.rsplit("/", 1)[-1]])

    hosts = Mirror()
    plan = plan_bundle(repo, get_text=hosts.get_text)
    assert plan["files"][0]["url"] == "https://mirror.example/Z/Zjgi_v2.0.fa.gz"
    assert not any(f.get("needs_token") for f in plan["files"])
    dest = tmp_path / "jgi"
    prov = fetch_bundle(repo, dest=dest, get_text=hosts.get_text, download=hosts.download,
                        environ={"ZOSTERA_JGI_TOKEN": "abc"})
    assert len(hosts.downloads) == 3 and all(h is None for _, h in hosts.downloads)   # token not sent to the mirror
    assert prov["feature_counts"] == {"genes": 2, "exons": 3} and check_bundle(dest) == []

    hosts.blobs["Zjgi_v2.0.fa.gz"] = b"a different file on the mirror"    # JGI's list still says the old MD5
    hosts.get_text = FakeHosts().get_text
    with pytest.raises(ReferenceError, match="does not match the host's"):
        fetch_bundle(repo, dest=tmp_path / "other", get_text=hosts.get_text, download=hosts.download, environ={})


def test_jgi_headers():
    assert jgi_headers({}) is None and jgi_headers({"ZOSTERA_JGI_TOKEN": " "}) is None
    assert jgi_headers({"ZOSTERA_JGI_TOKEN": "Bearer xyz"}) == {"Authorization": "Bearer xyz"}
    assert jgi_headers({"ZOSTERA_JGI_TOKEN": "xyz\n"}) == {"Authorization": "Bearer xyz"}


def test_token_is_not_sent_to_another_host():
    handler = _AuthStaysOnHost()
    req = urllib.request.Request("https://files-download.jgi.doe.gov/download_files/x/",
                                 headers={"Authorization": "Bearer abc"})
    same = handler.redirect_request(req, None, 302, "Found", {}, "https://files-download.jgi.doe.gov/other")
    assert same.get_header("Authorization") == "Bearer abc"
    away = handler.redirect_request(req, None, 302, "Found", {}, "https://storage.example/signed?x=1")
    assert away.get_header("Authorization") is None and not away.has_header("Authorization")


# --- organelles ----------------------------------------------------------------------

CHLOROPLAST = "ACGT" * 30 + "AC"     # 122 bp


def _set_jgi(repo, **fields):
    path = repo / "data" / "reference" / "genome_assemblies.yaml"
    registry = yaml.safe_load(path.read_text())
    next(a for a in registry["assemblies"] if a["assembly_id"] == "JGI").update(fields)
    path.write_text(yaml.safe_dump(registry))
    return registry, path


def _efetch(hosts, seq=CHLOROPLAST, acc="NC_9.1"):
    base = hosts.get_text

    def get_text(url):
        if url.startswith("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"):
            assert "db=nuccore" in url and url.endswith("id=" + acc), url
            return f">{acc} Zostera marina chloroplast, complete genome\n" + seq[:60] + "\n" + seq[60:] + "\n"
        return base(url)
    return get_text


def test_organelle_scaffolds_are_marked_and_checked(repo, tmp_path):
    _set_jgi(repo, organelle_scaffolds=[{"name": "chr2", "compartment": "mitochondrion", "length": 8}],
             organelle_like_scaffolds=[{"name": "chr1", "compartment": "chloroplast", "length": 12}])
    hosts = FakeHosts()
    dest = tmp_path / "jgi"
    prov = fetch_bundle(repo, dest=dest, get_text=hosts.get_text, download=hosts.download,
                        environ={"ZOSTERA_JGI_TOKEN": "abc"})
    assert (dest / "features" / "organelles.bed").read_text() == (
        "chr2\t0\t8\tmitochondrion\t.\t+\nchr1\t0\t12\tchloroplast_like\t.\t+\n")
    assert prov["alignment_fasta"] == "genomic.fna" and not (dest / "alignment.fna").exists()
    assert prov["organelle_decoys"] == [] and len(prov["organelle_sequences"]) == 2
    assert check_bundle(dest) == []

    _set_jgi(repo, organelle_scaffolds=[{"name": "chr2", "compartment": "mitochondrion", "length": 9}])
    with pytest.raises(ReferenceError, match="registered as 9 bp"):
        fetch_bundle(repo, dest=dest, get_text=hosts.get_text, download=hosts.download,
                     environ={"ZOSTERA_JGI_TOKEN": "abc"})
    _set_jgi(repo, organelle_scaffolds=[{"name": "chrM", "compartment": "mitochondrion", "length": 9}])
    with pytest.raises(ReferenceError, match="chrM is not a sequence"):
        fetch_bundle(repo, dest=dest, get_text=hosts.get_text, download=hosts.download,
                     environ={"ZOSTERA_JGI_TOKEN": "abc"})


def test_organelle_decoys_are_appended(repo, tmp_path):
    registry, path = _set_jgi(repo, organelle_decoys=True)
    registry["organelles"] = [
        {"accession": "NC_9.1", "compartment": "chloroplast", "length": len(CHLOROPLAST), "decoy": True},
        {"accession": "NC_8.1", "compartment": "mitochondrion", "length": 5, "decoy": False}]
    path.write_text(yaml.safe_dump(registry))
    hosts = FakeHosts()
    dest = tmp_path / "jgi"
    prov = fetch_bundle(repo, dest=dest, get_text=_efetch(hosts), download=hosts.download,
                        environ={"ZOSTERA_JGI_TOKEN": "abc"})
    assert prov["alignment_fasta"] == "alignment.fna"
    aln = (dest / "alignment.fna").read_text()
    assert aln.startswith((dest / "genomic.fna").read_text()) and ">NC_9.1 Zostera marina chloroplast" in aln
    assert "".join(aln.split(">NC_9.1")[1].splitlines()[1:]) == CHLOROPLAST
    assert (dest / "features" / "organelles.bed").read_text() == f"NC_9.1\t0\t{len(CHLOROPLAST)}\tchloroplast\t.\t+\n"
    assert prov["genome_length"] == 20 and (dest / "chrom.sizes").read_text().count("\n") == 2   # the assembly alone
    assert [d["accession"] for d in prov["organelle_decoys"]] == ["NC_9.1"]
    assert check_bundle(dest) == []

    with pytest.raises(ReferenceError, match="registered as 122 bp"):
        fetch_bundle(repo, dest=dest, get_text=_efetch(hosts, seq=CHLOROPLAST + "A"), download=hosts.download,
                     environ={"ZOSTERA_JGI_TOKEN": "abc"})
    with pytest.raises(ReferenceError, match="not NC_9.1"):
        fetch_bundle(repo, dest=dest,
                     get_text=lambda url: ">NC_7.1 other\nACGT\n" if "efetch" in url else hosts.get_text(url),
                     download=hosts.download, environ={"ZOSTERA_JGI_TOKEN": "abc"})


def test_decoys_requested_but_none_marked(repo, tmp_path):
    _set_jgi(repo, organelle_decoys=True)
    hosts = FakeHosts()
    with pytest.raises(ReferenceError, match="no organelle"):
        fetch_bundle(repo, dest=tmp_path / "jgi", get_text=hosts.get_text, download=hosts.download,
                     environ={"ZOSTERA_JGI_TOKEN": "abc"})


def test_real_registry_organelles():
    from zostera.reference import COMPARTMENTS, load_organelles

    jgi = resolve_assembly(REPO_ROOT)
    assert not jgi.get("organelle_decoys")         # v3.1 holds its own organelle genomes
    scaffolds = jgi["organelle_scaffolds"] + jgi["organelle_like_scaffolds"]
    assert {o["compartment"] for o in scaffolds} == set(COMPARTMENTS)
    assert len({o["name"] for o in scaffolds}) == len(scaffolds) == 9
    organelles = load_organelles(REPO_ROOT)
    assert len(organelles) == 4 and not any(o["decoy"] for o in organelles)
