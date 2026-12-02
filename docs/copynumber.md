# Copy number from depth

`zostera copynumber` turns the align workflow's mosdepth tracks into copy
number, per plant and per BioProject (PLAN.md 3.4, depth track). It is
herring's step (VENDORED_FROM_HERRING.md): GC correction and BUSCO
normalisation. The breakpoint and depth callers (delly, manta, CNVpytor) and
regenotyping come later.

It reads the depth tracks of the full-depth CRAM; the downsampled copies
(docs/workflows.md, Downsampling) are for the population analyses.

Run `zostera qc` first ([qc.md](qc.md)): a plant with low depth, high
duplication or uneven coverage gives copy number that looks like variation.

```bash
export ZOSTERA_REFERENCE=/home/shared/8TB_HDD_03/$USER/zostera/reference ZOSTERA_RESULTS=/home/shared/8TB_HDD_03/$USER/zostera/results
```

```bash
.venv/bin/zostera copynumber --bioproject PRJNA463024
```

It runs on the machine that holds `$ZOSTERA_RESULTS/depth`, needs no
container, and needs the reference workflow's BUSCO run
(`masks/busco_single_copy.bed`). Plants already done are skipped unless
`--force`; the BioProject files are rewritten every time. The assembly is the
registry's default (`Zmarina_668_v3.1`); `--reference-dir` alone also works,
and names the assembly after the bundle directory, as the align workflow does.

## Method

For each MAPQ tier (0 and 20), separately:

1. **Mask.** A 500 bp window passes if it is full length, on a sequence of at
   least 5 Mb that is not an organelle, has at most 1 % N, and has mean genmap
   mappability (k = 100, e = 2) of at least 0.9. On v3.1 the 5 Mb cut keeps
   Chr01–Chr06 and scaffold_7 (9.1 Mb) and leaves out every other scaffold,
   the organelle ones among them; the sequences in `features/organelles.bed`
   are also masked by name, so an assembly with a long organelle scaffold is
   safe. Every window still gets a copy number, flagged with `pass`.
   `--min-chrom-len` changes the cut for another assembly.
2. **GC correction, window GC.** Passing windows are binned by GC (1 % bins);
   each bin's factor is its median depth over the median of all passing
   windows. A bin needs 200 windows, or it takes the nearest supported bin's
   factor.
3. **GC correction, regional GC.** The same, on the corrected depth, by the
   mean GC of the 201 windows (about 100 kb) centred on each window, in 0.5 %
   bins. Herring needed this second pass: after the first alone, copy number
   in one truth-set fish fell from 2.1 to 1.1 across regional GC 0.39–0.49.
4. **Normalisation.** Each BUSCO complete single-copy gene's mean corrected
   depth (passing windows whose midpoint is in the gene); the median across
   genes is copy number 2 (`liliopsida_odb10`).
5. **Genes.** mosdepth's mean depth per gene, corrected with the gene's own GC
   and the regional GC at its midpoint, on the same baseline. Genes are not
   masked: for collapsed multicopy families the total depth is the answer
   (PLAN.md 3.4, gene presence/absence and family copy number).

What changed from herring: 500 bp windows instead of 1 kb (eelgrass genome is
a third of herring's, and the reference workflow's windows are 500 bp), so the
regional span is 201 windows to stay near 100 kb; organelles masked by name;
assembly names from the bundle, not an NCBI accession.

Eelgrass is a clonal plant and some plants may not be diploid. Copy number 2
here means "the depth of single-copy BUSCO genes": in a triploid or a hybrid it
is still the plant's own single-copy depth, so read absolute values with the
plant's ploidy in mind.

## Outputs

```
copynumber/<BP>/<sample>/<sample>.<ASM>.w500.q{0,20}.cn.bed.gz    chrom start end cn pass
copynumber/<BP>/<sample>/<sample>.<ASM>.genes.q{0,20}.cn.tsv.gz   gene_id chrom start end depth gc cn
copynumber/<BP>/<sample>/<sample>.<ASM>.cn_qc.json                QC, both GC curves, parameters
copynumber/<BP>/<BP>.<ASM>.genes.q{0,20}.cn.tsv.gz                gene x plant copy number
copynumber/<BP>/<BP>.<ASM>.cn_qc.tsv                              one row per plant and tier
```

QC columns: `genome_median_cn` is the median copy number of passing windows
(2 if the typical window is at BUSCO depth); `genome_cn_mad` is window-to-window
noise; `busco_cn_mad` and `busco_frac_cn_1.5_2.5` are the negative control
(BUSCO genes should sit at 2); `chrom_median_cn` is per chromosome.

## First result: JS201 (raven, 2026-12-01)

| | q0 | q20 |
|---|---|---|
| Passing windows | 177,381 | 177,381 |
| BUSCO genes with a passing window | 1,374 | 1,374 |
| BUSCO baseline depth | 27.0x | 26.9x |
| Genome median copy number | 1.93 | 1.92 |
| `genome_cn_mad` | 0.23 | 0.23 |
| BUSCO genes within 1.5–2.5 | 95.9 % | 95.8 % |

The fit is as tight as herring's best fish. A third of the genome passes the
mask (177,381 of about 521,000 windows); herring kept half. As there, the
genome median sits a little under 2.

## What herring found, to check for here

In herring's 12 truth-set fish, genome median copy number was 1.8–1.9, not 2,
because gene-dense windows had more depth than gene-poor ones and BUSCO genes
sit in gene-dense regions; some chromosomes were also low for no GC reason.
Herring's advice holds until the eelgrass pilot says otherwise: compare plants
at the same locus rather than reading absolute copy number off one plant, and
check `genome_median_cn` and `busco_frac_cn_1.5_2.5` before using a plant.

## Testing

`tests/test_copynumber.py` simulates two 300 kb chromosomes with strong GC
bias, a 150 kb organelle scaffold at six times nuclear depth, and one plant
with a 20 kb duplication; it checks that the duplication comes out at 3, BUSCO
genes at 2, and the organelle masked. On the align workflow's Docker test
output (`results/test/align`, two 30 kb chromosomes, so run with
`--min-chrom-len 10000` and a smaller GC-bin minimum), plant S2's duplicated
gene came out at 2.7 copies against 1.9–2.1 in the others.
