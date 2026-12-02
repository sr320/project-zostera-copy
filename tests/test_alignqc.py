"""Offline tests for `zostera qc` (src/zostera/alignqc.py) on hand-written QC files."""
from __future__ import annotations

import csv
import gzip
import json
import os
import shutil
from pathlib import Path

import pytest
from click.testing import CliRunner

from zostera import alignqc
from zostera.cli import main

REPO_ROOT = Path(__file__).resolve().parents[1]
ASM = "Zm_TEST"
BP = "PRJT"

FLAGSTAT = """\
{total} + 0 in total (QC-passed reads + QC-failed reads)
{total} + 0 primary
0 + 0 secondary
0 + 0 supplementary
{dup} + 0 duplicates
{dup} + 0 primary duplicates
{mapped} + 0 mapped (95.00% : N/A)
{mapped} + 0 primary mapped (95.00% : N/A)
{total} + 0 paired in sequencing
{half} + 0 read1
{half} + 0 read2
{proper} + 0 properly paired (90.00% : N/A)
"""

STATS = """\
# comment
SN\traw total sequences:\t{total}\t# excluding supplementary and secondary reads
SN\treads mapped:\t{mapped}
SN\treads paired:\t{total}\t# paired-end technology bit set
SN\treads MQ0:\t{mq0}\t# mapped and MQ=0
SN\terror rate:\t1.250000e-03\t# mismatches / bases mapped (cigar)
SN\tinsert size average:\t412.5
SN\tinsert size standard deviation:\t88.1
"""

MARKDUP = """\
COMMAND: samtools markdup -f x.txt - x.cram
READ: {total}
EXAMINED: {total}
DUPLICATE PAIR: {dup}
DUPLICATE TOTAL: {dup}
ESTIMATED_LIBRARY_SIZE: 123456
"""

ORGANELLES = "cp\t0\t2000\tchloroplast\t.\t+\nmt1\t0\t1000\tmitochondrion\t.\t+\nscaffold_9\t0\t1000\tchloroplast_like\t.\t+\n"
# sequence, length, depth per 500 bp window (scaffold_9 is partly organelle, so nuclear for depth)
SEQS = {"Chr01": (5000, [20] * 8 + [0, 40]), "Chr02": (6000, [5] * 12), "scaffold_9": (1000, [20, 20]),
        "scaffold_3": (1200, [20, 20, 7]), "cp": (2000, [400] * 4), "mt1": (1000, [60, 60])}
# Repeats: all of Chr02 and Chr01's zero-depth window are below the mappability cut.
LOW_MAPPABILITY = {("Chr02", s) for s in range(0, 6000, 500)} | {("Chr01", 4000)}


def _windows_table(bundle: Path) -> None:
    rows = ["chrom\tstart\tend\tgc\tn_frac\tmappability"]
    for c, (n, ds) in SEQS.items():
        for i in range(len(ds)):
            s = i * 500
            rows.append(f"{c}\t{s}\t{min(s + 500, n)}\t0.4\t0\t{0.3 if (c, s) in LOW_MAPPABILITY else 1}")
    (bundle / "windows").mkdir(parents=True, exist_ok=True)
    with gzip.open(bundle / "windows" / "windows_500.tsv.gz", "wt") as fh:
        fh.write("\n".join(rows) + "\n")


def _plant(results: Path, sample: str, *, total=1000, mapped=950, dup=100, mq0=20, reads=None, depth_scale=1.0):
    qc = results / "alignments" / BP / sample / "qc"
    qc.mkdir(parents=True)
    (qc / f"{sample}.{ASM}.flagstat.txt").write_text(
        FLAGSTAT.format(total=total, dup=dup, mapped=mapped, half=total // 2, proper=int(total * 0.9)))
    (qc / f"{sample}.{ASM}.stats.txt").write_text(STATS.format(total=total, mapped=mapped, mq0=mq0))
    (qc / f"{sample}.{ASM}.markdup.txt").write_text(MARKDUP.format(total=total, dup=dup))
    reads = reads or {"Chr01": 500, "scaffold_9": 50, "scaffold_3": 100, "cp": 250, "mt1": 50}
    (qc / f"{sample}.{ASM}.idxstats.txt").write_text(
        "".join(f"{c}\t{SEQS[c][0]}\t{n}\t0\n" for c, n in reads.items()) + f"*\t0\t0\t{total - mapped}\n")
    for run, n in (("SRR1", 600), ("SRR2", 400)):
        (qc / f"{run}.fastp.json").write_text(json.dumps({"summary": {
            "before_filtering": {"total_reads": n, "total_bases": n * 150},
            "after_filtering": {"total_reads": n - 10, "total_bases": (n - 10) * 150, "q30_bases": (n - 10) * 135}}}))
    dep = results / "depth" / BP / sample
    dep.mkdir(parents=True)
    for t, scale in ((0, 1.0), (20, 0.9)):
        lines = []
        for c, (n, ds) in SEQS.items():
            for i, d in enumerate(ds):
                lines.append(f"{c}\t{i * 500}\t{min(i * 500 + 500, n)}\t{d * scale * depth_scale:.2f}\n")
        with gzip.open(dep / f"{sample}.{ASM}.w500.q{t}.regions.bed.gz", "wt") as fh:
            fh.write("".join(lines))


@pytest.fixture
def world(tmp_path):
    repo = tmp_path / "repo"
    (repo / "data" / "reference").mkdir(parents=True)
    (repo / "metadata").mkdir()
    shutil.copy(REPO_ROOT / "data" / "data_host.yaml", repo / "data")
    (repo / "data" / "reference" / "genome_assemblies.yaml").write_text(
        f'assemblies:\n  - assembly_id: "{ASM}"\n    default: true\n    source: jgi\n')
    with (repo / "metadata" / "samples.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample_id", "bioproject", "run_accession", "dataset", "site", "region", "lat", "lon",
                    "sample_depth_x"])
        w.writerow(["P1", BP, "SRR1", "jgi_range_wide", "Hiroshima", "west_pacific", "34.3", "132.9", "35.0"])
        w.writerow(["P1", BP, "SRR2", "jgi_range_wide", "Hiroshima", "west_pacific", "34.3", "132.9", "35.0"])
    bundle = tmp_path / "ref" / ASM
    (bundle / "features").mkdir(parents=True)
    (bundle / "features" / "organelles.bed").write_text(ORGANELLES)
    _windows_table(bundle)
    results = tmp_path / "results"
    _plant(results, "P1")
    _plant(results, "P2", mapped=700, dup=400, depth_scale=0.3,
           reads={"Chr01": 150, "scaffold_9": 10, "scaffold_3": 40, "cp": 450, "mt1": 50})
    return repo, bundle, results


def test_parsers():
    fs = alignqc.parse_flagstat(FLAGSTAT.format(total=10, dup=1, mapped=9, half=5, proper=8))
    assert fs["in total"] == 10 and fs["primary mapped"] == 9 and fs["properly paired"] == 8 and fs["duplicates"] == 1
    st = alignqc.parse_stats(STATS.format(total=10, mapped=9, mq0=1))
    assert st["insert size average"] == 412.5 and st["reads MQ0"] == 1
    md = alignqc.parse_markdup(MARKDUP.format(total=10, dup=2))
    assert md["DUPLICATE TOTAL"] == 2 and "COMMAND" not in md
    assert alignqc.parse_idxstats("a\t10\t3\t0\n*\t0\t0\t5\n") == {"a": (10, 3, 0), "*": (0, 0, 5)}


def test_summary_of_one_plant(world):
    repo, bundle, results = world
    rows, notes = alignqc.build(results, repo, ASM, bundle, log=lambda m: None)
    assert [r["sample_id"] for r in rows] == ["P1", "P2"]
    assert notes == ["P2 is not in metadata/samples.tsv"]
    p1 = rows[0]
    assert p1["runs"] == "SRR1,SRR2" and p1["reads_raw"] == 1000
    assert p1["reads_trimmed_pct"] == 2.0 and p1["q30_pct"] == 90.0
    assert p1["mapped_pct"] == 95.0 and p1["properly_paired_pct"] == 90.0
    assert p1["duplication_pct"] == 10.0 and p1["estimated_library_size"] == 123456
    assert p1["insert_size_mean"] == 412.5 and p1["mq0_pct"] == pytest.approx(2.105, abs=1e-3)
    # 950 mapped: cp 250, mt1 50, scaffold_9 (partly organelle) 50, scaffold_3 (unplaced) 100
    assert p1["chloroplast_pct"] == pytest.approx(26.316, abs=1e-3)
    assert p1["mitochondrion_pct"] == pytest.approx(5.263, abs=1e-3)
    assert p1["organelle_pct"] == pytest.approx(31.579, abs=1e-3)
    assert p1["organelle_like_pct"] == pytest.approx(5.263, abs=1e-3)
    assert p1["unplaced_pct"] == pytest.approx(10.526, abs=1e-3)
    # Full-length nuclear windows: 10 on Chr01, 12 on Chr02, 2 on scaffold_9, 2 on scaffold_3 (its 200 bp
    # tail is dropped). Callable: 9 on Chr01 (not the zero-depth one), and those on the scaffolds.
    assert p1["callable_pct"] == pytest.approx(100 * 13 / 26, abs=1e-3)
    assert p1["nuclear_depth_q0"] == 20.0 and p1["nuclear_depth_q20"] == 18.0
    assert p1["nuclear_depth_all_q0"] == 12.5          # the repeats pull the every-window median down
    assert p1["q20_over_q0"] == 0.9
    assert p1["evenness_q20"] == pytest.approx(12 / 13, abs=1e-3)
    assert p1["chloroplast_over_nuclear"] == 20.0
    assert p1["site"] == "Hiroshima" and p1["sample_depth_x"] == "35.0"
    assert p1["flags"] == "" and rows[1]["downsampled_to"] == ""
    assert set(rows[1]["flags"].split(";")) == {"low_depth", "low_mapping", "high_duplication", "high_organelle"}


def test_downsampled_copies_are_listed(world):
    repo, bundle, results = world
    qc = results / "alignments" / BP / "P1" / "qc"
    for x in (15, 40, 8):
        (qc / f"P1.{ASM}.ds{x}.json").write_text("{}")
    rows, _ = alignqc.build(results, repo, ASM, bundle, log=lambda m: None)
    assert rows[0]["downsampled_to"] == "40,15,8"


def test_without_a_windows_table_every_window_counts(world):
    repo, bundle, results = world
    (bundle / "windows" / "windows_500.tsv.gz").unlink()
    rows, notes = alignqc.build(results, repo, ASM, bundle, log=lambda m: None)
    assert any("windows_500.tsv.gz not found" in n for n in notes)
    assert rows[0]["callable_pct"] is None and rows[0]["nuclear_depth_q0"] == 12.5


def test_cache_is_reused_until_an_input_changes(world):
    repo, bundle, results = world
    alignqc.build(results, repo, ASM, bundle, log=lambda m: None)
    cache = results / "alignments" / BP / "P1" / "qc" / f"P1.{ASM}.alignment_qc.json"
    data = json.loads(cache.read_text())
    data["mapped_pct"] = -1.0
    cache.write_text(json.dumps(data))
    rows, _ = alignqc.build(results, repo, ASM, bundle, log=lambda m: None)
    assert rows[0]["mapped_pct"] == -1.0                  # cached
    flag = results / "alignments" / BP / "P1" / "qc" / f"P1.{ASM}.flagstat.txt"
    later = cache.stat().st_mtime + 10
    os.utime(flag, (later, later))
    rows, _ = alignqc.build(results, repo, ASM, bundle, log=lambda m: None)
    assert rows[0]["mapped_pct"] == 95.0                  # rebuilt


def test_missing_depth_is_a_note_not_a_crash(world):
    repo, bundle, results = world
    (results / "depth" / BP / "P2" / f"P2.{ASM}.w500.q20.regions.bed.gz").unlink()
    rows, notes = alignqc.build(results, repo, ASM, bundle, log=lambda m: None)
    assert [r["sample_id"] for r in rows] == ["P1"]
    assert any(n.startswith(f"{BP}/P2: P2: missing") for n in notes)


def test_cli_writes_table(world, monkeypatch):
    repo, bundle, results = world
    monkeypatch.setenv("ZOSTERA_REPO", str(repo))
    monkeypatch.setenv("ZOSTERA_RESULTS", str(results))
    monkeypatch.setenv("ZOSTERA_REFERENCE", str(bundle.parent))
    res = CliRunner().invoke(main, ["qc"])
    assert res.exit_code == 0, res.output
    out = results / "qc" / f"alignment_qc.{ASM}.tsv"
    table = list(csv.DictReader(out.open(), delimiter="\t"))
    assert list(table[0]) == alignqc.COLUMNS and len(table) == 2
    assert "2 plant(s), 1 flagged" in res.output

    res = CliRunner().invoke(main, ["qc", "--bioproject", "PRJX"])
    assert res.exit_code != 0 and "not found" in res.output


def test_cli_copynumber_reports_missing_depth(world, monkeypatch):
    repo, bundle, results = world
    monkeypatch.setenv("ZOSTERA_REPO", str(repo))
    monkeypatch.setenv("ZOSTERA_REFERENCE", str(bundle.parent))
    res = CliRunner().invoke(main, ["copynumber", "--bioproject", "PRJX", "--results", str(results)])
    assert res.exit_code != 0 and "PRJX not found" in res.output
