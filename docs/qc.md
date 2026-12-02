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
| `callable_pct` | `<bundle>/windows/windows_500.tsv.gz` | Share of full-length nuclear windows that are callable: at most 1 % N and mean mappability (k = 100, e = 2) of at least 0.9, the mask copy number fits on |
| `nuclear_depth_q0`, `nuclear_depth_q20` | mosdepth, 500 bp windows | Median depth over the callable nuclear windows, zero-depth ones included. The depth that decides downsampling (q0) |
| `nuclear_depth_all_q0` | | The same over every full-length nuclear window, repeats included, for comparison |
| `q20_over_q0` | | How much depth MAPQ 20 removes |
| `evenness_q20` | | Share of callable windows within 0.5–1.5 times the median |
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
| `high_mq0` | `mq0_pct` > 50 |

The thresholds are guesses until more pilot plants are in (`FLAGS` in
`src/zostera/alignqc.py`); `high_mq0` was raised from 10 to 50 % after JS201
had 34 %. Heterozygosity and ploidy, which would catch
mixed samples and hybrids, need variant calls and are not here.

## JS201, the first real plant (raven, 2026-12-01)

One Japanese plant (PRJNA463024, two runs, 30 M pairs, 35x nominal) gave the
first real numbers, and showed why depth has to be taken over callable
windows only:

| | |
|---|---|
| Mapped | 98.9 % |
| Duplicates | 4.8 % |
| Chloroplast, mitochondrion | 8.1 %, 2.0 % of mapped reads; chloroplast at 153 times nuclear depth |
| On unanchored scaffolds | 16.9 % |
| MAPQ 0 | 34 % of mapped reads; MAPQ 20 keeps 70 % of depth |
| Insert size, error rate | 684 bp, 1.6 % |
| Depth over every nuclear window | 22.2x (q0), 15.4x (q20), only a quarter of windows within half to 1.5 times it |
| Depth over callable windows | about 26x (copy number's mask: 177,381 windows, a third of the genome) |

About two thirds of the eelgrass genome is repeat or otherwise unmappable at
k = 100, and reads there map at MAPQ 0 or pile up. The first version of this
table took depth and evenness over every window, flagged JS201 `uneven` and
`high_mq0`, and the downsampling step would have under-measured deep plants
the same way. Both now use the callable windows. The 1.6 % error rate is
probably divergence between a Japanese plant and the Finnish reference plus
heterozygosity, worth comparing across the panel.

## On the simulated test data

On the align workflow's Docker test run (`results/test/align`), all three
plants map 100 % (the reads were simulated from the genome), the chloroplast
scaffold carries 23.6–24.6 % of reads at 3.1–3.6 times nuclear depth, and
duplication is 5–10 %.
