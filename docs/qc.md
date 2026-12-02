# Alignment QC: one row per plant

`zostera qc` reads what workflows/align leaves for each plant and writes one
table with a row per plant, joined to its metadata from `metadata/samples.tsv`.
It answers: is this plant's alignment fit for copy number?

```bash
.venv/bin/zostera qc
```

With `$ZOSTERA_RESULTS` and `$ZOSTERA_REFERENCE` set as in
[workflows.md](workflows.md), this reads every plant under
`$ZOSTERA_RESULTS/alignments/` and writes
`$ZOSTERA_RESULTS/qc/alignment_qc.Zmarina_668_v3.1.tsv`. `--bioproject`
(repeatable) narrows it; `--out` writes elsewhere. Each plant's summary is
cached as `qc/<sample>.<ASM>.alignment_qc.json` beside its QC files and rebuilt
only when an input is newer (or with `--force`), so re-running over hundreds
of plants is quick. It needs no container.

## Columns

| Column | From | Meaning |
|---|---|---|
| `runs`, `reads_raw`, `reads_trimmed_pct`, `q30_pct` | fastp JSON per run | Reads before trimming, the share fastp dropped, Q30 share of kept bases |
| `reads_primary`, `mapped_pct`, `properly_paired_pct` | flagstat | Primary alignments and their mapping rate. Reads that don't map are mostly not eelgrass (epiphytes, bacteria, other plants) |
| `mq0_pct`, `error_rate`, `insert_size_mean`, `insert_size_sd` | samtools stats | Share of mapped reads at MAPQ 0 (repeats), mismatch rate, fragment size |
| `duplication_pct`, `estimated_library_size` | markdup | DUPLICATE TOTAL over EXAMINED |
| `chloroplast_pct`, `mitochondrion_pct`, `organelle_pct` | idxstats, `features/organelles.bed` | Share of mapped reads on organelle scaffolds |
| `organelle_like_pct` | idxstats | On the three scaffolds that are only partly organelle (`_like`); counted apart and treated as nuclear for depth |
| `unplaced_pct` | idxstats | On other unanchored scaffolds (`scaffold_*`) |
| `nuclear_depth_q0`, `nuclear_depth_q20` | mosdepth, 500 bp windows | Median depth over full-length windows on every non-organelle sequence, zero-depth windows included |
| `q20_over_q0` | | How much depth MAPQ 20 removes |
| `evenness_q20` | | Share of nuclear windows within 0.5–1.5 times the median |
| `chloroplast_over_nuclear` | | Chloroplast depth over nuclear depth, about the chloroplast genomes per nuclear genome copy |
| `downsampled_to` | `qc/<sample>.<ASM>.ds<X>.json` | Depths the align workflow made downsampled copies at, deepest first ([workflows.md](workflows.md#downsampling)); empty for a plant kept at full depth only |
| `dataset` … `sample_depth_x` | `metadata/samples.tsv` | Plant metadata; `sample_depth_x` is the nominal depth (bases over genome size), to compare with the measured `nuclear_depth_q20` |
| `flags` | | See below |

## Flags

A flag is a prompt to look, not an exclusion; `include` in
`metadata/samples.tsv` is where a plant is dropped, with a reason.

| Flag | When |
|---|---|
| `low_depth` | `nuclear_depth_q20` < 10 |
| `low_mapping` | `mapped_pct` < 90 |
| `high_duplication` | `duplication_pct` > 30 |
| `high_organelle` | `organelle_pct` > 50 |
| `uneven` | `evenness_q20` < 0.8 |
| `high_mq0` | `mq0_pct` > 10 |

The thresholds are guesses until the pilot plants are in (`FLAGS` in
`src/zostera/alignqc.py`). Heterozygosity and ploidy, which would catch
mixed samples and hybrids, need variant calls and are not here.

## On the simulated test data

On the align workflow's Docker test run (`results/test/align`), all three
plants map 100 % (the reads were simulated from the genome), the chloroplast
scaffold carries 23.6–24.6 % of reads at 3.1–3.6 times nuclear depth, and
duplication is 5–10 %.
