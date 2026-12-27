# Mirroring eelgrass FASTQ to gannet

`zostera mirror-fastq` runs on raven, a little every night, until every
included run is on gannet. Compute on Hyak then starts from that copy
(PLAN.md 3.2). The code is vendored unchanged from project-herring-copy
(`VENDORED_FROM_HERRING.md`), which took it from project-white-whale; that
project's `docs/fastq_mirror.md` has the full account of the checks and the
ledger.

## What is mirrored

The BioProjects in `data/mirror_projects.yaml`, in that order: the truth-set
plants, the reference clone, the JGI range-wide panel (201 single-plant
BioProjects, each with its own `raw/<BIOPROJECT>/` directory and ledger), the
fine-scale and regional sets, then the deep clonal-lineage sets.

- Before `metadata/samples.tsv` lists a project: every run that is WGS, OTHER
  or WGA, Illumina, genomic, and taxid 29655, 419131 or 3410003. Other runs
  (long reads, Hi-C, RNA-seq, RAD-seq) are reported, not mirrored.
- Once `metadata/samples.tsv` has rows for a project (columns `run_accession`,
  `bioproject`, `include`): exactly the runs marked `include` = yes.

The table now lists every project ([samples.md](samples.md)). It excludes one
run, SRR21814109 in PRJNA887384, registered with 6,300 bases, so the mirror
takes 728 runs and 1,456 files; the figures below still count that run.

By ENA's sizes on 2026-12-01 the list comes to 729 runs, 1,458 files and
5.68 TB:

| BioProject | Files | GB |
|---|---|---|
| PRJNA1237350 | 42 | 302 |
| PRJNA701932 | 4 | 195 |
| PRJNA41721 | 32 | 192 |
| JGI panel (201 projects) | 598 | 1,956 |
| PRJNA887384 | 480 | 549 |
| PRJNA891275 | 46 | 304 |
| PRJNA887464 | 30 | 49 |
| PRJNA806459 | 24 | 144 |
| PRJEB50028 | 82 | 136 |
| PRJNA972892 | 10 | 42 |
| PRJNA575339 | 20 | 60 |
| PRJNA1029757 | 4 | 225 |
| PRJNA557092 | 54 | 722 |
| PRJNA1025927 | 32 | 802 |

## How each run is fetched

1. The `.sra` is located in NCBI's AWS bucket with NCBI's locator, downloaded
   (resuming a partial file) and checked against NCBI's MD5.
2. `fasterq-dump --split-3`, then pigz, under ENA's file names
   (`<RUN>_1.fastq.gz`, `<RUN>_2.fastq.gz`).
3. Both mates must have the same number of reads, and reads and bases must
   equal ENA's `read_count` and `base_count`.
4. The file is copied to gannet with rsync, its MD5 recomputed there, and a row
   added to `raw/<BIOPROJECT>/mirror_manifest.tsv`.

A run falls back to ENA's FASTQ when NCBI has no full-quality copy or a check
fails. ENA files are checked against ENA's MD5 and then decompressed to check
that each holds whole 4-line records, as many as ENA's read count. A run's files
are published together or not at all. A converted FASTQ is not byte-identical
to ENA's, so check copies against the ledger's `md5`, not ENA's.

### Runs that fail both ways

Some deposited runs are malformed at both archives, so neither copy passes
(herring met four in a 2012 submission). The mirror reports such a run as
failed and says so. Add it to `exclude_runs` in `data/mirror_projects.yaml`,
with the reason, so the nightly mirror stops fetching it; `--plan` lists
excluded runs.

First check that the run is not one of a whole project failing at exactly half
ENA's read count. Some submitters' `read_count` counts each mate of a pair, not
pairs: read_count x read length then equals `base_count`. PRJEB50028 (Norway)
is one: every run failed every night from 2026-12-03 to 2026-12-19 with, for
example, "11,596,736 records, ENA reports 23,193,472 reads" at both archives
(ERR7994634: 40,679,684 x 151 bp = 6,142,632,284 bases). List such a project
under `read_count_per_mate` in `data/mirror_projects.yaml` instead: each paired
file must then hold read_count / 2 records, and the NCBI path still requires
ENA's `base_count` to the base. Excluding the runs would drop the study.

## Once, before the first run

On gannet, create the project directory (from raven, which has key access):

```bash
ssh sr320@gannet.fish.washington.edu 'mkdir -p /volume1/v1_web/project-zostera-copy/raw && chmod 755 /volume1/v1_web/project-zostera-copy /volume1/v1_web/project-zostera-copy/raw'
```

On raven, in a checkout of this repo (Python 3.10 or newer):

```bash
python3 -m venv .venv && .venv/bin/pip install -e .
```

```bash
export ZOSTERA_SRATOOLKIT=/home/shared/sratoolkit.3.0.2-ubuntu64
export ZOSTERA_PIGZ=/home/shared/pigz-2.8/bin/pigz
export ZOSTERA_MIRROR_STAGING=/home/shared/8TB_HDD_03/$USER/zostera/mirror-staging
.venv/bin/zostera mirror-fastq --plan
```

`--plan` asks ENA about each of the 214 projects in turn and took about eight
minutes on 2026-12-01; every nightly run starts with the same queries.

The tool paths are the ones white-whale recorded on raven on 2026-10-23.
Herring's and white-whale's mirrors may be running nightly on the same disks:
use a separate staging and `--tmp` directory, start at a different hour, and
check `df -h` before raising `--jobs`.

## First real run

Mirror one small project end to end before starting cron (one JGI plant, two
runs, about 6 GB):

```bash
.venv/bin/zostera mirror-fastq --accession PRJNA463024 --jobs 2 --threads 4 --tmp /home/shared/16TB_HDD_01/$USER/zostera/mirror-tmp
```

Most runs are 5–25 Gb of bases, but a few are 230–342 Gb (115–166 GB of
FASTQ each): one in PRJNA701932, near the top of the list, and the rest in the
clonal-lineage projects at the end (PRJNA1029757, PRJNA557092, PRJNA1025927).
`--tmp` needs roughly 3–4 times the `.sra` size per run in flight, so check
its free space and use `--jobs 1` for those projects.

## Nightly from cron

```cron
# 02:00 every night: up to 500 GB, 3 runs at a time
0 2 * * * cd $HOME/project-zostera-copy && ZOSTERA_SRATOOLKIT=/home/shared/sratoolkit.3.0.2-ubuntu64 ZOSTERA_PIGZ=/home/shared/pigz-2.8/bin/pigz ZOSTERA_MIRROR_STAGING=/home/shared/8TB_HDD_03/$USER/zostera/mirror-staging .venv/bin/zostera mirror-fastq --jobs 3 --threads 4 --tmp /home/shared/16TB_HDD_01/$USER/zostera/mirror-tmp --max-gb 500 >> $HOME/zostera-mirror.log 2>&1
```

At 500 GB a night the whole set takes about twelve nights. A second copy started
while one is running exits at once, and the exit code is 1 when any run failed.

`--max-gb` counts gzipped sizes, but an NCBI conversion holds far more while it
runs: the `.sra`, the uncompressed FASTQ (2 bytes a base plus up to ~150 bytes of
headers a read, about 6x the gzipped size) and the new gzipped copy in staging,
and fasterq-dump's scratch, about the FASTQ's size, in `--tmp`. A Baltic run of
89 GB gzipped peaks near 690 GB in staging. Before each run starts, the mirror
reserves that much on each disk, shared with the runs going at once, and skips the
run (logged `skip`, listed as failed, tried again the next night) if it would leave
less than `--min-free-gb` free. The staging disk on raven is shared and was 99 %
full on 2026-12-23.

A conversion's work dir (`staging/<accession>/<run>`) and scratch (`--tmp/<run>`)
are removed when it ends. If the mirror is killed mid-conversion they stay behind,
and nothing resumes from them, so the next run of that accession removes them
first (logged `note ... left by an interrupted conversion`). Before this, the
leftovers of two conversions stopped on 2026-12-23 (1.7 TB) took the room the
runs needed and every later night skipped them.

| Option | Meaning |
|---|---|
| `--plan` | Show what is mirrored and what is left; download nothing |
| `--accession PRJ…` | Only these (repeatable) |
| `--source ncbi\|ena` | `ncbi` (default) converts NCBI's `.sra`, ENA as fallback per run; `ena` uses ENA's FASTQ only |
| `--jobs N` | Runs at once (default 4) |
| `--threads N` | fasterq-dump / pigz threads per run (default 4) |
| `--tmp DIR` | fasterq-dump scratch (default `<staging>/tmp`) |
| `--limit-rate MB/s` | Total download cap across all jobs |
| `--max-gb G` | Stop starting new runs once G GB (ENA's sizes) are queued in this run |
| `--min-free-gb G` | Leave a run for a later night if it would take the staging or `--tmp` disk below G GB free (default 50) |
| `--no-verify-remote` | Skip the MD5 on gannet |
| `--dest DIR` | Mirror into a local directory instead (testing) |

## Not here yet

- Long reads (PacBio, ONT) for the truth set: the mirror selects and checks
  paired Illumina runs only.
- Staging from the mirror onto klone under a byte budget (PLAN.md section 4);
  it comes with the Nextflow workflow in the pilot phase.
