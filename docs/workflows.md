# Reference and alignment workflows

Two Nextflow workflows take the mirrored reads to CRAM files and depth tracks
(PLAN.md 3.3–3.4). They are herring's (VENDORED_FROM_HERRING.md), with the
same profiles and conventions: `desktop`, `raven` and `klone`, containers for
every tool, and no machine path in any config (each machine sets `ZOSTERA_*`
variables instead; see `config/base.config`).

| Step | Command | Writes |
|---|---|---|
| 1. Fetch the reference | `zostera fetch-reference` | `<bundle>/genomic.fna`, `genomic.gff3`, `chrom.sizes`, `features/genes.bed`, `exons.bed`, `organelles.bed`, `gene_info.tsv`, `reference_provenance.json` ([reference.md](reference.md)) |
| 2. Build its index and masks | `nextflow run workflows/reference` | `<bundle>/genomic.fna.fai`, `bwamem2/`, `masks/mappability_k100_e2.bedgraph.gz`, `masks/busco_single_copy.bed`, `windows/windows_500.tsv.gz`, `reference_workflow.json` |
| 3. Choose runs | `zostera samplesheet --accession <BIOPROJECT>` | `samplesheets/<BIOPROJECT>.tsv` |
| 4. Align and compute depth | `nextflow run workflows/align` | `$ZOSTERA_RESULTS/alignments/`, `depth/`, `runs/` |
| 5. Check each plant | `zostera qc` | `$ZOSTERA_RESULTS/qc/alignment_qc.<ASSEMBLY>.tsv` ([qc.md](qc.md)) |
| 6. Copy number | `zostera copynumber --bioproject <BIOPROJECT>` | `$ZOSTERA_RESULTS/copynumber/<BIOPROJECT>/` ([copynumber.md](copynumber.md)) |
| 7. Upload | `rsync` to gannet | `reference/`, `alignments/`, `depth/`, `qc/`, `copynumber/` on gannet |

`<bundle>` is `$ZOSTERA_REFERENCE/Zmarina_668_v3.1`. Steps 5 and 6 are
Python, run where the results are, with no container.

## Organelles

A leaf library holds many chloroplast and mitochondrial reads. They must land
on organelle sequence, or they pile onto nuclear copies of organelle DNA and
look like duplications (PLAN.md 3.3).

v3.1 already contains its organelle genomes. Aligning the NCBI chloroplast
(NC_036014.1) and both mitochondrion versions (NC_035345.1; OR336317.1 and
OR336318.1) to it with minimap2 found each covered over more than 99.9% of its
length, and only by unanchored scaffolds: `scaffold_70` is the chloroplast,
and `scaffold_52`, `_360`, `_372`, `_838` and `_1407` are mitochondrion.
Three more are partly organelle (`scaffold_935`, `_848`, `_1469`), probably
nuclear insertions or chimeras. No match of 1 kb or more fell on a chromosome.

So nothing is added to v3.1: appending the NCBI genomes would give every
organelle read two equally good places and MAPQ 0. Instead
`features/organelles.bed` names these nine scaffolds, from
`organelle_scaffolds` in `data/reference/genome_assemblies.yaml`, and each
sample's `idxstats` gives the organelle share of its reads. Nuclear depth is
taken from the chromosomes and the other scaffolds.

For an assembly without its organelles, `organelle_decoys: true` in the
registry makes `fetch-reference` append the NCBI genomes as
`alignment.fna`; `reference_provenance.json` then names that as
`alignment_fasta`, and both workflows use it.

## What each step does

**workflows/reference** builds into the bundle, on the FASTA its
provenance names as `alignment_fasta`. Each step is stored, so a re-run only
builds what is missing.

- `samtools faidx`.
- bwa-mem2 index. `genome.sha256` records which FASTA it was built from, and the align workflow refuses an index that doesn't match.
- genmap mappability, with k = 100 and up to 2 mismatches.
- One row per 500 bp window: GC fraction (of A/C/G/T bases), N fraction and mean mappability. These are the GC covariate and the mappability mask.
- BUSCO `liliopsida_odb10` (monocots) in genome mode. Its complete single-copy genes are the copy-number-2 baseline for normalisation.

**samplesheet** takes plants and runs from `metadata/samples.tsv`: only runs
marked `include`, under the table's `sample_id`. It reads ENA's run report for
each run's files, and keeps a run only when every file is in the gannet ledger
with ENA's current MD5. The sheet records the ledger's MD5 of the gannet copy.
`--dataset jgi_range_wide` builds one sheet across all 201 BioProjects of the
JGI panel; `--limit` takes the first plants only.

**workflows/align**, per run, then per plant:

1. **fastp** checks each FASTQ against the ledger MD5 (a bad transfer fails here), trims adapters, and splits the reads into chunks of `chunk_reads` (20 M reads or pairs), so every task fits klone's 4.5 h checkpoint window. The thread count is set per run from the sheet's `read_count`.
2. **bwa-mem2 mem** aligns each chunk, with one read group per run, then `samtools fixmate -m` and sort.
3. **samtools merge** combines all chunks of all runs of a plant, then **markdup** marks duplicates without removing them, and the result is written as CRAM against the bundle's FASTA.
4. **samtools stats**, **flagstat** and **idxstats**: mapping rate, insert size, duplication, a GC-depth table, and reads per sequence (so the organelle share).
5. **mosdepth** at MAPQ ≥ 0 and MAPQ ≥ 20, in 500 bp windows (the reference table's windows) and per gene. It excludes duplicate, secondary, QC-fail and unmapped reads, and counts overlapping mates once.
6. **Downsampling** (below): the plant's nuclear depth from its MAPQ 0 windows, then a `ds<X>` copy of the CRAM at each depth it qualifies for.
7. **run_manifest.json** records tool versions, parameters, the commit and a copy of the sample sheet.

Outputs follow gannet's layout (`data/data_host.yaml`), so step 5 is a straight copy:

```
alignments/<BIOPROJECT>/<sample>/<sample>.<ASSEMBLY>.cram(.crai), <sample>.<ASSEMBLY>.ds<X>.cram(.crai)
alignments/<BIOPROJECT>/<sample>/qc/  <run>.fastp.json, <sample>.<ASSEMBLY>.markdup.txt, .stats.txt, .flagstat.txt, .idxstats.txt, .ds<X>.json
depth/<BIOPROJECT>/<sample>/<sample>.<ASSEMBLY>.w500.q{0,20}.regions.bed.gz, .genes.q{0,20}.regions.bed.gz
runs/<run name>/run_manifest.json, samplesheet.tsv
```

FASTQ is read from `ZOSTERA_FASTQ_SOURCE`. By default that is gannet over HTTPS
(`https://gannet.fish.washington.edu/v1_web/project-zostera-copy/raw`), and
Nextflow stages each file into the work directory. Set it to a local directory
if the reads are already on the machine.

## Downsampling

Depth differs tenfold between studies (the California truth set is at
178–230x, the JGI panel near 30x). So that depth does not track study,
plants above 60x also get a 40x copy for the population analyses (PLAN.md
3.3). The full-depth CRAM is always kept: copy number (`zostera copynumber`,
which normalises depth anyway) and the somatic question use it.

The decision is on **measured** nuclear depth, not the nominal depth in
`metadata/samples.tsv`: a leaf library loses a quarter or more of its reads to
the chloroplast, plus unmapped reads and duplicates. `NUCLEAR_DEPTH` takes the
median of the MAPQ 0 window track over the callable nuclear windows (full
length, off the organelle scaffolds, at most 1 % N, mappability at least 0.9
in the reference's windows table), duplicates excluded: the same number
`zostera qc` reports as `nuclear_depth_q0`. Taking every window instead would
count the repeats, two thirds of the eelgrass genome, and under-measure
depth: 22x against 26x for JS201. `DOWNSAMPLE` then keeps each read pair with probability
target / depth (`samtools view --subsample`, fixed seed 42), so mates stay
together and duplicate flags are kept, and writes
`<sample>.<ASSEMBLY>.ds40.cram` with a `qc/<sample>.<ASSEMBLY>.ds40.json`
recording the depth, fraction, seed and reads in and out.

| Parameter | Default | |
|---|---|---|
| `downsample_above` | 60 | Plants above this get the population copy |
| `downsample_to` | 40 | Its depth; 0 turns it off |
| `downsample_ladder` | none | Further depths for validation, each made for every plant deeper than it |
| `downsample_seed` | 42 | |

For the truth set (PLAN.md 3.6), add `--downsample_ladder 30,15,8`: a
200x plant then gets 40x, 30x, 15x and 8x copies. A plant at or below 60x gets
no copy, and its full CRAM is its population CRAM; the `downsampled_to`
column of `zostera qc` says which copies each plant has.

On the simulated plants (test profile: above 20x to 15x, ladder 10), the
copies came out at 14.8x, 9.9x and 10.0x median nuclear depth, with no mate
left unpaired.

## On raven: the one-plant pilot

The pilot is JS201 (PRJNA463024, Japan: Hiroshima), the plant the mirror test
put on gannet: two runs, 30 M pairs, 35x nominal (bases over genome size).

Once, in the repo checkout (the same `.venv` as the mirror):

```bash
cd ~/project-zostera-copy && git pull && .venv/bin/pip install -e .
```

```bash
nextflow -version
```

Nextflow must be 24.10 or later. Containers run with the system Singularity
(`/usr/bin/singularity`), as in herring.

Pull the container images before the first run, and again after any change to
a `container` line. The script pulls one image at a time, which avoids the
blob-cache collision that broke herring's first reference run:

```bash
bin/pull-images.sh
```

In every shell that runs these steps (tmux included), put kept data on the
bulk disk:

```bash
export ZOSTERA_REFERENCE=/home/shared/8TB_HDD_03/$USER/zostera/reference ZOSTERA_RESULTS=/home/shared/8TB_HDD_03/$USER/zostera/results
```

### 1–2. Reference (a few hours, mostly BUSCO)

```bash
.venv/bin/zostera fetch-reference
```

Then in tmux:

```bash
nextflow run workflows/reference -profile raven
```

### 3–4. Align the pilot plant

```bash
.venv/bin/zostera samplesheet --accession PRJNA463024
```

```bash
nextflow run workflows/align -profile raven --samplesheet samplesheets/PRJNA463024.tsv
```

Add `-resume` after any interruption.

### 5–6. Check the plant, then copy number

```bash
.venv/bin/zostera qc
```

JS201's numbers are in [qc.md](qc.md#js201-the-first-real-plant-raven-2026-12-01):
about 26x over the callable genome against 35x nominal, 10 % organelle
reads, 5 % duplicates. The alignment took 1 h 24 min and 28.6 CPU hours,
about one CPU hour per million read pairs.

```bash
.venv/bin/zostera copynumber --bioproject PRJNA463024
```

Check `genome_median_cn` and `busco_frac_cn_1.5_2.5` in
`copynumber/PRJNA463024/PRJNA463024.Zmarina_668_v3.1.cn_qc.tsv`
([copynumber.md](copynumber.md)).

### 7. Upload

The `.gz` originals stay in the bundle so `--check` and re-runs work:

```bash
rsync -av $ZOSTERA_REFERENCE/ sr320@gannet.fish.washington.edu:/volume1/v1_web/project-zostera-copy/reference/
```

```bash
rsync -av $ZOSTERA_RESULTS/alignments $ZOSTERA_RESULTS/depth $ZOSTERA_RESULTS/runs $ZOSTERA_RESULTS/qc $ZOSTERA_RESULTS/copynumber sr320@gannet.fish.washington.edu:/volume1/v1_web/project-zostera-copy/
```

Once that has finished cleanly, remove the batch's work directory
(`/home/shared/16TB_HDD_01/$USER/zostera/work`).

### Disk and CPU

- **Work directory** is on `/home/shared/16TB_HDD_01`, which the nightly
  mirrors also use for scratch (2.1 TB free on 2026-12-01). A batch needs
  roughly 2.5 times its FASTQ size there; the pilot needs about 15 GB. Check
  `df -h /home/shared/16TB_HDD_01` before a large batch, and avoid running a
  large batch on a night the mirror converts a very large run.
- **CPU**: at most two alignment tasks at once, 13 CPUs each, out of the 32
  the profile allows. Lower `ZOSTERA_MAX_CPUS` if raven is busy.

## On klone

The same workflows with `-profile klone`: tasks go to `ckpt-all` (account
`srlab`), each capped at the 4.5 h checkpoint window and retried six times;
the chunked alignment keeps every task inside that window. Work, caches and
results go on the lab fileset `/gscratch/srlab/$USER/zostera`, never
`/gscratch/scrubbed`, whose shared quota filled and killed white-whale runs on
2026-11-25; fastp, bwa-mem2 and markdup use the node's `/scr`. Lessons from
white-whale and AREE: the Nextflow head job runs on a non-preemptible
partition, never on a login node or `ckpt-all`; `TMPDIR` is never exported in
it (Slurm passes it into every task's container).

The Hyak rolling window (PLAN.md section 4), which admits plants only as space
frees up, is not built. Until it is, run klone in batches of about ten plants
(about 100 GB of JGI FASTQ: the work directory peaks near 2.5 times that), and
clear the work directory between batches.

### Which plants

Only plants on gannet can run. The mirror takes up to 500 GB a night in
`data/mirror_projects.yaml` order: from ENA sizes, the first night brings the
truth set and the Finnish clone, the second the first 40 or so JGI plants.
The first klone batch is ten JGI plants: small, typical of the panel, and
enough to measure what PLAN.md lists as unknown (gannet to klone transfer
rate, preemption cost, quota). The truth set, at 178–230x, follows with
`--downsample_ladder 30,15,8`.

### Once: environment, images, reference

Done on klone 2026-12-02 in about an hour, as below.

The repo goes on the lab fileset with the other klone projects (AREE,
white-whale), not in the 10 GB home directory: the head job writes its logs
and `.nextflow/` into the checkout. On a login node:

```bash
cd /gscratch/srlab/$USER/github && git clone https://github.com/sr320/project-zostera-copy.git && cd project-zostera-copy
```

The environment build and the image pulls are too heavy for a login node, and
Apptainer is on compute nodes; take one for both:

```bash
salloc -A coenv -p compute -c 4 --mem 16G -t 3:00:00
```

One conda environment holds Nextflow, Java and `zostera` (Python 3.10 or
later), as AREE's did. The lab's miniforge (`/gscratch/srlab/$USER/miniforge3`)
already puts environments on gscratch (`conda config --show envs_dirs`); check
that before the first build if yours is a different install. About 10 min:

```bash
mamba create -y -n zostera -c conda-forge -c bioconda python=3.12 nextflow openjdk=17 && conda activate zostera && pip install -e . && nextflow -version
```

pip may take numpy from `~/.local` rather than install it in the environment
(it did on 2026-12-02: numpy 2.3.0). That works; if `~/.local` changes,
`pip install --ignore-installed numpy` puts a copy in the environment.

Check room on the lab fileset (a batch peaks near 250 GB), then pull the
container images one at a time (as on raven; avoids the blob-cache collision).
Seven images, a few minutes:

```bash
hyakstorage /gscratch/srlab; bin/pull-images.sh klone
```

Then `exit` the compute node, and from the checkout on the login node copy the
reference bundle from gannet over HTTPS (no key needed), as a job. It checks
every file the provenance lists against its SHA-256, and the bwa-mem2 index
against the FASTA it was built from; it ends `ok: ... matches its provenance`
(2.0 GB, a few minutes on klone):

```bash
sbatch bin/klone-fetch-reference.sh
```

### Each batch

In every shell, with the environment active (`sbatch` passes it on to the
head job):

```bash
conda activate zostera && cd /gscratch/srlab/$USER/github/project-zostera-copy && git pull && pip install -e .
```

```bash
export ZOSTERA_REFERENCE=/gscratch/srlab/$USER/zostera/reference ZOSTERA_RESULTS=/gscratch/srlab/$USER/zostera/results
```

The sample sheet: the first ten JGI plants (by `sample_id`) that are on
gannet and not yet aligned there. `--skip-aligned` asks gannet for each plant's
CRAM, so the next batch's sheet, made the same way, picks up where this one
stopped. A plant waits until every one of its included runs is on gannet, so it
is never aligned from part of its reads and then skipped as done. For projects
whose ENA `read_count` counts both mates (`read_count_per_mate` in
`data/mirror_projects.yaml`), the sheet's `read_count` is half of ENA's, the
per-file count fastp's threads are sized from. It reads ENA and the gannet
ledgers; a login node is fine for this:

```bash
zostera samplesheet --dataset jgi_range_wide --skip-aligned --limit 10 --out samplesheets/klone-batch1.tsv
```

The head job (`bin/klone-head.sbatch`: 2 CPUs, 8 GB, 4 days on `coenv
compute`; when that is full, `sbatch -A srlab -p cpu-g2-mem2x ...` or `-A
coenv -p cpu-g2`, white-whale's order; `hyakalloc` shows what is free):

```bash
sbatch bin/klone-head.sbatch align --samplesheet samplesheets/klone-batch1.tsv
```

Its log is `zostera-head-<job id>.log` in the checkout; `squeue -u $USER`
shows the head job and its `nf-` task jobs. After any stop, the same command
with `-resume` added. Nextflow's head job downloads each FASTQ from gannet into
the work directory, and fastp checks its MD5 before trimming.

When it has finished, on klone:

```bash
zostera qc
```

Copy number runs once per BioProject, and each JGI plant is its own:

```bash
for bp in $(tail -n +2 samplesheets/klone-batch1.tsv | cut -f3 | sort -u); do zostera copynumber --bioproject $bp; done
```

### Results to gannet, then clear

Upload straight from klone, as a job: gannet refuses SSH from klone's login
nodes (the connection closes before key exchange), but accepts it from compute
nodes with the `klone_to_gannet` key that `~/.ssh/config` on klone names for
`gannet` (checked 2026-12-09). Routing through raven or a desktop is slower and
stalled for batch 1.

`zostera qc` and `zostera copynumber` on klone write tables of this batch's
plants only, but two kinds of file on gannet cover more than one batch:
`qc/alignment_qc.<ASSEMBLY>.tsv` (every plant) and each study's cohort files in
`copynumber/<BIOPROJECT>/` (every plant of that study). A plain upload replaces
them. `zostera merge-gannet` reads gannet over HTTPS and adds its plants to
both before the copy; a plant in both keeps klone's row. For a study listed in
`data/cn_correction.yaml`, `zostera cn-correct` then rewrites its noise-corrected
gene matrix over the merged cohort ([copynumber.md](copynumber.md), Library
noise). `bin/klone-upload.sbatch` runs both, uploads, and fails unless a dry-run rsync then finds nothing left to copy:

```bash
sbatch bin/klone-upload.sbatch
```

Batches 1-7 each brought new studies, so their cohort files did not collide;
batch 8 (2026-12-12) was the first to add plants to studies already on gannet.

Once the job prints GANNET MATCHES KLONE, on klone remove the batch's work directory and results:

```bash
rm -rf /gscratch/srlab/$USER/zostera/work /gscratch/srlab/$USER/zostera/results
```

Record each batch's wall time, CPU hours (from the run's
`runs/<name>/run_manifest.json` and `sacct`), and how long the FASTQ took to
arrive from gannet: they size the rolling window.

## Variant evidence (workflows/call)

`workflows/call` takes aligned per-sample CRAM files and produces per-sample
short-read structural variant evidence and SNP/indel gVCFs (PLAN.md 3.4), laid
out to rsync straight onto gannet (`data/data_host.yaml`):

```
evidence/<BIOPROJECT>/<sample>/<sample>.<ASSEMBLY>.delly.bcf(.csi)
evidence/<BIOPROJECT>/<sample>/<sample>.<ASSEMBLY>.manta.diploidSV.vcf.gz(.tbi)
evidence/<BIOPROJECT>/<sample>/<sample>.<ASSEMBLY>.manta.candidateSmallIndels.vcf.gz(.tbi)
evidence/<BIOPROJECT>/<sample>/<sample>.<ASSEMBLY>.cnvpytor.{pytor,tsv}
evidence/<BIOPROJECT>/<sample>/<sample>.<ASSEMBLY>.snps.g.vcf.gz(.tbi)
evidence/<BIOPROJECT>/<sample>/<sample>.<ASSEMBLY>.snps.stats.txt
runs/<run name>/run_manifest.json, samplesheet.tsv
```

- **Sample sheet** (`--samplesheet`): tab-separated with required columns
  `sample_id`, `bioproject`, `cram`, `crai` and optional `layout` (default
  `PAIRED`), `role` (default `population`), `nuclear_depth`.
- **CRAM source** (`ZOSTERA_CRAM_SOURCE` / `--cram_source`): bare filenames
  resolve under `<cram_source>/<BIOPROJECT>/<sample>/<file>` (defaulting to
  gannet over HTTPS); absolute paths and URLs are used directly.
- **Organelles**: `NUCLEAR_REGIONS` excludes organelle scaffolds from
  `features/organelles.bed` (keeping `_like` scaffolds) for `delly -x`,
  `manta --callRegions`, and `bcftools -R`.
- **Paired-end gating**: `DELLY_CALL` and `MANTA_CALL` run on `PAIRED` samples
  only; `CNVPYTOR_CALL` and `BCFTOOLS_CALL` run on all samples.
- **Pool-seq guard**: rows with `role=pool` (such as `PRJNA891275`, Jeffery et
  al. 2024) are rejected by default so pooled DNA is never fed into diploid
  calling or genet assignment. Pass `--allow_pools true` only if you intend to
  override this.

Run on klone, raven or the test fixtures:

```bash
zostera call-samplesheet --dataset jgi_range_wide --skip-called --limit 40 --out samplesheets/call-batch1.tsv
```

```bash
zostera call-samplesheet --accession PRJNA463024 --full-depth --qc alignment_qc.Zmarina_668_v3.1.tsv
```

`zostera call-samplesheet` reads `metadata/samples.tsv` and
`alignment_qc.<ASSEMBLY>.tsv` (local via `--qc` or `--results`, else gannet
over HTTPS), drops `role=pool` rows unless `--include-pools` is set, prefers
`.ds40.cram` copies when listed in `downsampled_to` (pass `--full-depth` to
keep full-depth CRAMs), and supports `--skip-called` and `--exclude-flagged` /
`--exclude-flag`.

```bash
sbatch bin/klone-head.sbatch call --samplesheet samplesheets/call-batch1.tsv
```

```bash
nextflow run workflows/call -profile raven --samplesheet samplesheets/call-batch1.tsv
```

## Genet assignment (zostera genets)

`zostera genets` identifies clonal ramets from a merged multi-sample SNP VCF
(`.vcf` or `.vcf.gz`), clusters samples into genets by pairwise IBS and
opposite-homozygote rate (`0/0` vs `1/1`), and picks one representative per
genet (preferring unflagged plants with the highest measured nuclear depth
from `--qc`):

```bash
zostera genets --vcf cohort.snps.vcf.gz --out-dir results/genets --qc alignment_qc.Zmarina_668_v3.1.tsv
```

It skips `role=pool` samples (such as `PRJNA891275`) unless `--include-pools`
is set, and writes `genets.tsv`, `pairwise_ibs.tsv.gz`, and
`genets_summary.json` (including `expected_genet` split/merge checks and
single-linkage chaining warnings).

## Assembly truth set (workflows/truthset)

`workflows/truthset` aligns query assemblies (such as the 11 California
assemblies on Figshare, `data/reference/genome_assemblies.yaml`) against the
primary reference (`Zmarina_668_v3.1`) to build the Phase 2 assembly-based SV
truth set and gene presence/absence table (PLAN.md 3.4, 3.6):

```
assemblies/<ID>/<ID>.vs.<REF>.bam(.bai)
assemblies/<ID>/<ID>.vs.<REF>.svim_asm.{vcf.gz,vcf.gz.tbi,summary.tsv}
assemblies/<ID>/<ID>.vs.<REF>.syri.{vcf,out,summary}    # level == chromosome only
assemblies/<ID>/<ID>.vs.<REF>.gene_coverage.tsv.gz
runs/<run name>/run_manifest.json, samplesheet.tsv
```

- **Fetch and build sample sheet:**

```bash
zostera fetch-reference --assembly Zmar913-Mar3
zostera truthset-samplesheet --source figshare --out samplesheets/truthset.tsv
```

- `zostera truthset-samplesheet` uses `asm5` for *Z. marina* and `asm10` for
  *Z. pacifica* / hybrids, and skips assemblies under a reservation or
  first-publication window (`laZosMari18_*`) unless `--include-reserved` is
  passed.
- **`SyRI` chromosome subsetting:** `PREPARE_SYRI` subsets reference, query,
  and BAM to shared sequences matching `syri_chrom_regex` (`^Chr[0-9]+$`) so
  unanchored scaffold name collisions (e.g. `scaffold_7` is 9.1 Mb in `v3.1`
  vs 160 kb in `Zmar913-Mar3`) cannot break `SyRI`.
- Run on klone or raven:

```bash
sbatch bin/klone-head.sbatch truthset --samplesheet samplesheets/truthset.tsv
```

```bash
nextflow run workflows/truthset -profile raven --samplesheet samplesheets/truthset.tsv
```

## Testing

```bash
python tests/fixtures/make_workflow_fixtures.py
```

This writes a tiny simulated genome (two 30 kb chromosomes and a 5 kb
"chloroplast" scaffold) and four runs under `results/test/`. One plant carries
an extra copy of a 4 kb segment and should show about 1.5× depth there; every
library has about a quarter of its reads on the chloroplast scaffold.

```bash
nextflow run workflows/reference -profile test -stub && nextflow run workflows/align -profile test -stub
```

The stub runs check the DAG; CI runs them on every push
(`.github/workflows/nextflow.yml`). With Docker, `-profile test,docker` runs
every real tool except BUSCO. Run the reference workflow before align.
