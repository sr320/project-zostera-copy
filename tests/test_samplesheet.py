"""Offline tests for `zostera samplesheet` (src/zostera/samplesheet.py)."""
from __future__ import annotations

import csv
import shutil
from pathlib import Path

import pytest
from click.testing import CliRunner

from zostera import samplesheet
from zostera.cli import main

REPO_ROOT = Path(__file__).resolve().parents[1]

# Plants as metadata/samples.tsv names them; SRR7 is marked include = no.
TABLE = [
    ("JS201", "SAMN1", "PRJT", "SRR1", "jgi_range_wide", "yes"),
    ("JS201", "SAMN1", "PRJT", "SRR2", "jgi_range_wide", "yes"),     # second run, same plant
    ("SE_3", "SAMN3", "PRJT", "SRR3", "jgi_range_wide", "yes"),       # single-end
    ("B_4", "SAMN4", "PRJT", "SRR4", "jgi_range_wide", "yes"),
    ("B_5", "SAMN5", "PRJT", "SRR5", "jgi_range_wide", "yes"),
    ("B_7", "SAMN7", "PRJT", "SRR7", "jgi_range_wide", "no"),
    ("K_1", "SAMN8", "PRJU", "SRR8", "kiel_seedlings", "yes"),
]


@pytest.fixture
def repo(tmp_path):
    r = tmp_path / "repo"
    (r / "data").mkdir(parents=True)
    (r / "metadata").mkdir()
    shutil.copy(REPO_ROOT / "data" / "data_host.yaml", r / "data")
    (r / "data" / "mirror_projects.yaml").write_text(
        "library_strategies: [WGS, OTHER]\nplatforms: [ILLUMINA]\nlibrary_sources: [GENOMIC]\ntaxids: [29655]\n"
        "projects:\n  - accession: PRJT\n  - accession: PRJU\n")
    with (r / "metadata" / "samples.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample_id", "sample_accession", "bioproject", "run_accession", "dataset", "include"])
        w.writerows(TABLE)
    return r


def _run(run, sample, files, reads="100"):
    paired = len(files) == 2
    return {"run_accession": run, "sample_accession": sample, "sample_alias": "ignored",
            "library_strategy": "OTHER", "library_layout": "PAIRED" if paired else "SINGLE",
            "library_source": "GENOMIC", "instrument_platform": "ILLUMINA", "tax_id": "29655",
            "read_count": reads, "base_count": "1",
            "fastq_ftp": ";".join(f"ftp.sra.ebi.ac.uk/vol1/{f}" for f in files),
            "fastq_md5": ";".join(f"ena-{f}" for f in files),
            "fastq_bytes": ";".join("10" for _ in files)}


REPORT = {
    "PRJT": [
        _run("SRR1", "SAMN1", ["SRR1_1.fastq.gz", "SRR1_2.fastq.gz"]),
        _run("SRR2", "SAMN1", ["SRR2_1.fastq.gz", "SRR2_2.fastq.gz"]),
        _run("SRR3", "SAMN3", ["SRR3.fastq.gz"]),
        _run("SRR4", "SAMN4", ["SRR4_1.fastq.gz", "SRR4_2.fastq.gz"]),
        _run("SRR5", "SAMN5", ["SRR5_1.fastq.gz", "SRR5_2.fastq.gz"]),
        _run("SRR7", "SAMN7", ["SRR7_1.fastq.gz", "SRR7_2.fastq.gz"]),
    ],
    "PRJU": [_run("SRR8", "SAMN8", ["SRR8_1.fastq.gz", "SRR8_2.fastq.gz"])],
}


def _ledger(files, stale=()):
    return {f: {"run_accession": f.split("_")[0].split(".")[0], "file": f, "md5": f"gannet-{f}",
                "ena_md5": "old" if f in stale else f"ena-{f}"} for f in files}


ALL = ["SRR1_1.fastq.gz", "SRR1_2.fastq.gz", "SRR2_1.fastq.gz", "SRR2_2.fastq.gz", "SRR3.fastq.gz",
       "SRR4_1.fastq.gz", "SRR4_2.fastq.gz", "SRR5_1.fastq.gz",              # SRR5 half mirrored
       "SRR7_1.fastq.gz", "SRR7_2.fastq.gz"]                                # mirrored, but include = no


def _fetch(acc):
    return REPORT[acc]


def test_rows_take_plants_from_the_sample_table(repo):
    rows, notes = samplesheet.build(repo, "PRJT", _ledger(ALL), fetch_runs=_fetch)
    rows = samplesheet.limit_samples(rows, None)
    got = [(r["sample_id"], r["run_accession"], r["layout"]) for r in rows]
    assert got == [("B_4", "SRR4", "PAIRED"), ("JS201", "SRR1", "PAIRED"), ("JS201", "SRR2", "PAIRED"),
                   ("SE_3", "SRR3", "SINGLE")]
    srr1 = rows[1]
    assert srr1["md5_1"] == "gannet-SRR1_1.fastq.gz" and srr1["fastq_2"] == "SRR1_2.fastq.gz"
    assert srr1["sample_accession"] == "SAMN1" and srr1["read_count"] == "100"
    assert rows[3]["fastq_2"] == "" and rows[3]["md5_2"] == ""
    assert any("not (fully) on gannet" in n and "SRR5" in n for n in notes)
    assert any("not marked include" in n for n in notes)       # SRR7


def test_stale_ledger_rows_runs_and_limit(repo):
    rows, _ = samplesheet.build(repo, "PRJT", _ledger(ALL, stale={"SRR4_2.fastq.gz"}),
                                runs=["SRR4", "SRR1"], fetch_runs=_fetch)
    assert [r["run_accession"] for r in rows] == ["SRR1"]
    rows, _ = samplesheet.build(repo, "PRJT", _ledger(ALL), fetch_runs=_fetch)
    assert {r["sample_id"] for r in samplesheet.limit_samples(rows, 2)} == {"B_4", "JS201"}


def test_plant_with_a_run_not_yet_on_gannet_waits(repo):
    # JS201 has two runs; with only SRR1 mirrored it would be aligned from SRR1 alone, marked
    # done on gannet, and SRR2 never added (--skip-aligned leaves aligned plants out).
    files = [f for f in ALL if not f.startswith("SRR2_2")]
    rows, notes = samplesheet.build(repo, "PRJT", _ledger(files), fetch_runs=_fetch)
    assert "JS201" not in {r["sample_id"] for r in rows}
    assert {r["sample_id"] for r in rows} == {"B_4", "SE_3"}
    assert any("left out until all their runs" in n and "JS201" in n for n in notes)
    assert not any("left out until" in n and "B_5" in n for n in notes)   # nothing of B_5 to drop

    rows, notes = samplesheet.build(repo, "PRJT", _ledger(files), runs=["SRR1"], fetch_runs=_fetch)
    assert [r["run_accession"] for r in rows] == ["SRR1"]          # --run asks for that run alone
    assert not any("left out until" in n for n in notes)


def test_read_count_is_per_file_when_ena_counts_each_mate(repo):
    cfg = repo / "data" / "mirror_projects.yaml"
    cfg.write_text(cfg.read_text() + "read_count_per_mate: [PRJT]\n")
    rows, _ = samplesheet.build(repo, "PRJT", _ledger(ALL), fetch_runs=_fetch)
    by_run = {r["run_accession"]: r["read_count"] for r in rows}
    assert by_run["SRR1"] == "50" and by_run["SRR4"] == "50"      # ENA's 100 counts both mates
    assert by_run["SRR3"] == "100"                                 # single-end: one file, as ENA says
    rows, _ = samplesheet.build(repo, "PRJU", _ledger(["SRR8_1.fastq.gz", "SRR8_2.fastq.gz"]),
                                fetch_runs=_fetch)
    assert rows[0]["read_count"] == "100"                          # other projects unchanged


def test_accessions_for(repo):
    assert samplesheet.accessions_for(repo, dataset="kiel_seedlings") == ["PRJU"]
    assert samplesheet.accessions_for(repo, accessions=["PRJT"]) == ["PRJT"]
    with pytest.raises(samplesheet.SampleSheetError, match="no dataset"):
        samplesheet.accessions_for(repo, dataset="nope")
    with pytest.raises(samplesheet.SampleSheetError, match="not in"):
        samplesheet.accessions_for(repo, accessions=["PRJX"])


def _write_ledger(path, files):
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["run_accession", "file", "md5", "ena_md5"], delimiter="\t")
        w.writeheader()
        w.writerows(_ledger(files).values())


def test_cli_writes_sheet(repo, tmp_path, monkeypatch):
    monkeypatch.setenv("ZOSTERA_REPO", str(repo))
    monkeypatch.setattr("zostera.mirror.fetch_run_report", _fetch)
    ledger = tmp_path / "mirror_manifest.tsv"
    _write_ledger(ledger, ALL)
    out = tmp_path / "sheet.tsv"
    res = CliRunner().invoke(main, ["samplesheet", "--accession", "PRJT", "--ledger", str(ledger), "--out", str(out)])
    assert res.exit_code == 0, res.output
    sheet = list(csv.DictReader(out.open(), delimiter="\t"))
    assert list(sheet[0]) == samplesheet.COLUMNS and len(sheet) == 4

    res = CliRunner().invoke(main, ["samplesheet", "--dataset", "jgi_range_wide", "--ledger", str(ledger)])
    assert res.exit_code != 0 and "single --accession" in res.output


def test_cli_reads_each_ledger_from_gannet(repo, tmp_path, monkeypatch):
    import urllib.error

    monkeypatch.setenv("ZOSTERA_REPO", str(repo))
    monkeypatch.setattr("zostera.mirror.fetch_run_report", _fetch)
    ledger = tmp_path / "ledger.tsv"
    _write_ledger(ledger, ALL)
    asked = []

    def get_text(url):
        asked.append(url)
        if "/raw/PRJT/" in url:
            return ledger.read_text()
        raise urllib.error.HTTPError(url, 404, "not found", {}, None)

    monkeypatch.setattr("zostera.net.get_text", get_text)
    out = tmp_path / "both.tsv"
    res = CliRunner().invoke(main, ["samplesheet", "--accession", "PRJT", "--accession", "PRJU", "--out", str(out)])
    assert res.exit_code == 0, res.output
    assert sorted(u.rsplit("/raw/", 1)[1] for u in asked) == ["PRJT/mirror_manifest.tsv", "PRJU/mirror_manifest.tsv"]
    assert "1 of 2 BioProject(s) asked have no run on gannet yet" in res.output
    assert len(list(csv.DictReader(out.open(), delimiter="\t"))) == 4


def test_skip_aligned_leaves_out_plants_on_gannet(repo):
    rows, _ = samplesheet.build(repo, "PRJT", _ledger(ALL), fetch_runs=_fetch)
    base = "https://gannet.test/project"
    present = {samplesheet.aligned_url(base, {"bioproject": "PRJT", "sample_id": "JS201"}, "ASM")}
    kept, done = samplesheet.skip_aligned(rows, present.__contains__, base, "ASM")
    assert done == ["JS201"]
    assert sorted({r["sample_id"] for r in kept}) == ["B_4", "SE_3"]
    assert "https://gannet.test/project/alignments/PRJT/JS201/JS201.ASM.cram" in present


def test_plants_come_from_the_sample_table(repo):
    got = [(p["sample_id"], p["bioproject"]) for p in samplesheet.plants(repo, ["PRJT", "PRJU"])]
    assert got == [("B_4", "PRJT"), ("B_5", "PRJT"), ("JS201", "PRJT"), ("K_1", "PRJU"), ("SE_3", "PRJT")]
    assert [p["sample_id"] for p in samplesheet.plants(repo, ["PRJT"], runs=["SRR3", "SRR7"])] == ["SE_3"]


def test_collect_asks_only_for_the_plants_needed():
    plant_list = [{"sample_id": s, "bioproject": b} for s, b in
                  [("A", "P1"), ("B", "P2"), ("C", "P3"), ("D", "P4"), ("E", "P5")]]
    have = {"P1": [], "P2": ["B"], "P3": ["C"], "P4": ["D"], "P5": ["E"]}   # P1 not mirrored
    asked = []

    def build_one(acc):
        asked.append(acc)
        return acc, [{"sample_id": s, "run_accession": "R" + s} for s in have[acc]], []

    rows, results = samplesheet.collect(plant_list, build_one, 2)
    assert [r["sample_id"] for r in rows] == ["B", "C"]
    assert asked == ["P1", "P2", "P3"] and set(results) == {"P1", "P2", "P3"}
    asked.clear()
    rows, _ = samplesheet.collect(plant_list, build_one, None)
    assert [r["sample_id"] for r in rows] == ["B", "C", "D", "E"] and len(asked) == 5


def test_cli_skips_aligned_and_limits_before_ena(repo, tmp_path, monkeypatch):
    import urllib.error

    monkeypatch.setenv("ZOSTERA_REPO", str(repo))
    fetched = []

    def fetch(acc):
        fetched.append(acc)
        return REPORT[acc]

    monkeypatch.setattr("zostera.mirror.fetch_run_report", fetch)
    ledger = tmp_path / "ledger.tsv"
    _write_ledger(ledger, ALL + ["SRR8_1.fastq.gz", "SRR8_2.fastq.gz"])

    def get_text(url):
        if "/raw/" in url:
            return ledger.read_text()
        raise urllib.error.HTTPError(url, 404, "not found", {}, None)

    monkeypatch.setattr("zostera.net.get_text", get_text)
    monkeypatch.setattr("zostera.net.url_exists", lambda u: "/PRJT/" in u)   # every PRJT plant aligned
    monkeypatch.setattr("zostera.reference.resolve_assembly", lambda repo, a: "ASM")
    monkeypatch.setattr("zostera.reference.bundle_name", lambda a: "ASM")
    out = tmp_path / "next.tsv"
    res = CliRunner().invoke(main, ["samplesheet", "--accession", "PRJT", "--accession", "PRJU",
                                    "--skip-aligned", "--limit", "1", "--out", str(out)])
    assert res.exit_code == 0, res.output
    assert fetched == ["PRJU"]
    assert [r["sample_id"] for r in csv.DictReader(out.open(), delimiter="\t")] == ["K_1"]


def test_url_exists():
    import urllib.error

    from zostera.net import url_exists

    class Ok:
        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

    def opener(code):
        def f(req, timeout):
            assert req.get_method() == "HEAD"
            if code == 200:
                return Ok()
            raise urllib.error.HTTPError(req.full_url, code, "x", {}, None)
        return f

    assert url_exists("https://x/a", opener=opener(200)) is True
    assert url_exists("https://x/a", opener=opener(404)) is False
    with pytest.raises(urllib.error.HTTPError):
        url_exists("https://x/a", opener=opener(500), backoff=[], sleep=lambda s: None)
