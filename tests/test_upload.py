"""zostera merge-gannet: a batch's QC table and cohort files keep gannet's plants."""
from __future__ import annotations

import gzip
import io
import json
import urllib.error
from pathlib import Path

import pytest

from zostera import upload
from zostera.copynumber import TIERS, Params, sample_outputs

ASM = "Zmarina_668_v3.1"
ROOT = "https://gannet.example/v1_web/project-zostera-copy"
GENES = ["g1", "g2"]


def qc_json(sample: str) -> bytes:
    m = {"median_depth_pass": 40.0, "busco_baseline_depth": 41.0, "genome_median_cn": 2.0, "genome_cn_mad": 0.1,
         "busco_genes": 1374, "busco_cn_mad": 0.05, "busco_frac_cn_1.5_2.5": 0.97, "windows_pass": 177381}
    return json.dumps({"sample": sample, "assembly": ASM, "tiers": {f"q{t}": m for t in TIERS}}).encode()


def genes(cn: str) -> bytes:
    return gzip.compress(("gene_id\tcn\n" + "".join(f"{g}\t{cn}\n" for g in GENES)).encode())


def write_plant(out_dir, sample, cn="2.0"):
    o = sample_outputs(out_dir, sample, ASM, Params())
    o["dir"].mkdir(parents=True)
    o["qc"].write_bytes(qc_json(sample))
    for t in TIERS:
        o[f"genes_q{t}"].write_bytes(genes(cn))


class Gannet:
    """A fake gannet: URL -> bytes; anything else is a 404."""

    def __init__(self, files: dict[str, bytes]):
        self.files = files
        self.asked: list[str] = []

    def __call__(self, url: str) -> bytes:
        self.asked.append(url)
        if url not in self.files:
            raise urllib.error.HTTPError(url, 404, "Not Found", {}, io.BytesIO())
        return self.files[url]


def gannet_study(bp: str, samples: list[str], cn="1.9") -> dict[str, bytes]:
    base = f"{ROOT}/copynumber/{bp}"
    files = {f"{base}/{bp}.{ASM}.cn_qc.tsv":
             ("sample\ttier\n" + "".join(f"{s}\tq{t}\n" for s in samples for t in TIERS)).encode()}
    for s in samples:
        o = sample_outputs(Path("."), s, ASM, Params())
        files[f"{base}/{s}/{o['qc'].name}"] = qc_json(s)
        for t in TIERS:
            files[f"{base}/{s}/{o[f'genes_q{t}'].name}"] = genes(cn)
    return files


def cohort_samples(out_dir, bp):
    with gzip.open(out_dir / f"{bp}.{ASM}.genes.q20.cn.tsv.gz", "rt") as fh:
        return fh.readline().rstrip("\n").split("\t")[1:]


def test_cohort_takes_gannets_plants(tmp_path):
    bp = "PRJNA1"
    out = tmp_path / "copynumber" / bp
    write_plant(out, "new1", cn="2.0")
    fake = Gannet(gannet_study(bp, ["old1", "old2"]))
    fetched, cohort = upload.merge_cohort(out, bp, ASM, ROOT, fake)
    assert fetched == ["old1", "old2"]
    assert cohort == ["new1", "old1", "old2"]
    assert cohort_samples(out, bp) == ["new1", "old1", "old2"]
    qc_rows = (out / f"{bp}.{ASM}.cn_qc.tsv").read_text().splitlines()[1:]
    assert sorted({r.split("\t")[0] for r in qc_rows}) == ["new1", "old1", "old2"]


def test_klones_plant_is_not_replaced_by_gannets(tmp_path):
    bp = "PRJNA1"
    out = tmp_path / "copynumber" / bp
    write_plant(out, "both", cn="2.0")
    fake = Gannet(gannet_study(bp, ["both"], cn="9.9"))
    fetched, cohort = upload.merge_cohort(out, bp, ASM, ROOT, fake)
    assert fetched == [] and cohort == ["both"]
    with gzip.open(out / f"{bp}.{ASM}.genes.q20.cn.tsv.gz", "rt") as fh:
        assert "9.9" not in fh.read()


def test_new_study_has_no_cohort_on_gannet(tmp_path):
    out = tmp_path / "copynumber" / "PRJNA2"
    write_plant(out, "a")
    fetched, cohort = upload.merge_cohort(out, "PRJNA2", ASM, ROOT, Gannet({}))
    assert fetched == [] and cohort == ["a"]


def test_gannet_plant_missing_a_file_stops(tmp_path):
    bp = "PRJNA1"
    out = tmp_path / "copynumber" / bp
    write_plant(out, "new1")
    files = gannet_study(bp, ["old1"])
    files.pop(next(u for u in files if u.endswith(".genes.q0.cn.tsv.gz")))
    with pytest.raises(upload.UploadError, match="old1"):
        upload.merge_cohort(out, bp, ASM, ROOT, Gannet(files))


def qc_table(rows, cols=("sample_id", "bioproject", "mapped_pct")):
    return ("\t".join(cols) + "\n" + "".join("\t".join(r) + "\n" for r in rows)).encode()


def test_qc_table_merges_klone_first(tmp_path):
    path = tmp_path / "t.tsv"
    path.write_bytes(qc_table([("b", "P1", "99.0")]))
    counts = upload.merge_qc(path, qc_table([("a", "P1", "90.0"), ("b", "P1", "50.0")]))
    assert counts == (1, 2, 2)
    assert path.read_text().splitlines() == ["sample_id\tbioproject\tmapped_pct", "a\tP1\t90.0", "b\tP1\t99.0"]


def test_qc_table_with_other_columns_stops(tmp_path):
    path = tmp_path / "t.tsv"
    path.write_bytes(qc_table([("b", "P1", "99.0")]))
    with pytest.raises(upload.UploadError, match="columns"):
        upload.merge_qc(path, qc_table([("a", "P1")], cols=("sample_id", "bioproject")))


def test_prepare_merges_everything_and_is_rerunnable(tmp_path):
    (tmp_path / "qc").mkdir()
    qc = tmp_path / "qc" / f"alignment_qc.{ASM}.tsv"
    qc.write_bytes(qc_table([("new1", "PRJNA1", "99.0")]))
    write_plant(tmp_path / "copynumber" / "PRJNA1", "new1")
    files = gannet_study("PRJNA1", ["old1"])
    files[f"{ROOT}/qc/{qc.name}"] = qc_table([("old1", "PRJNA1", "95.0"), ("x", "PRJNA9", "97.0")])
    log = []
    for _ in range(2):
        upload.prepare(tmp_path, ASM, ROOT + "/", Gannet(files), log=log.append)
    assert [r.split("\t")[0] for r in qc.read_text().splitlines()[1:]] == ["new1", "old1", "x"]
    assert cohort_samples(tmp_path / "copynumber" / "PRJNA1", "PRJNA1") == ["new1", "old1"]
    assert log[-1] == "copynumber/PRJNA1: 0 plant(s) fetched from gannet, 2 in the cohort files"
