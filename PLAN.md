# Eelgrass copy number and structural variation from public genomic data: project plan

Drafted 2026-12-01, modelled on project-herring-copy (`PLAN.md` there). Dataset
numbers come from an ENA query run that day (`metadata/ena-runs-*.tsv`, every
Zosteraceae run: 6,329 runs). Depths are estimates from total bases over an
assumed ~260 Mb *Zostera marina* genome and have not been checked sample by
sample. Statements about what a dataset was designed for come from its ENA
study title and still need checking against the source paper (phase 0).

## 1. Aim and questions

Use every suitable public whole-genome dataset for eelgrass (*Zostera marina*)
to build one consistently processed catalogue of copy number variants (CNVs)
and structural variants (SVs: deletions, duplications, insertions, inversions,
presence/absence of genes), then ask what that variation says about local
adaptation and resilience. Comparisons are spatial. The public data hold no
usable time series, so there is no temporal aim.

1. **Landscape.** How much of the eelgrass genome varies in copy number or
   structure, which genes and gene families are involved, and how does SV
   diversity compare to SNP diversity within and among populations?
2. **History.** How much SV differentiation is explained by colonisation
   history alone (Pacific origin, Atlantic colonisation, post-glacial
   bottlenecks)? This is the neutral baseline for everything below.
3. **Local adaptation.** Do CNVs and SVs differ among populations along
   environmental axes more than neutral structure predicts? The axes the data
   cover: latitude and temperature on four coastlines (NE Pacific, NW Pacific,
   NW Atlantic, NE Atlantic to Mediterranean), salinity (Baltic), the warm
   range edge (Mediterranean, southern California, North Carolina), and
   adjacent bays and tidal positions in northern California.
4. **Parallelism.** Are the same genes or families environment-associated on
   more than one coastline? Each coastline is an independent replicate of the
   temperature gradient.
5. **Resilience.** How much standing SV variation does each population hold
   (SV heterozygosity, gene presence/absence, deleterious SV load), and is it
   lower at range edges and in highly clonal meadows? Are environment-associated
   variants enriched for functions tied to stress tolerance (heat response,
   osmoregulation, light harvesting, flowering time, pathogen defence)?
6. **Somatic variation (secondary).** Do ramets of old clones differ in copy
   number or structure? The deep clonal-lineage datasets allow it and they are
   needed anyway as replicates (3.5).

## 2. Data available

### Core WGS datasets (short read, Illumina, *Z. marina* unless noted)

| BioProject | Samples | Total | Approx. depth | Space | Role |
|---|---|---|---|---|---|
| 201 single-sample projects, PRJNA4562xx–PRJNA4632xx ("Zostera marina \<ID\> Resequencing", JGI) | 201 individuals, 299 runs | 2.9 Tb | 25–100x | 16 locations worldwide, 10–12 per site: Alaska (2), Oregon/Washington, Bodega Bay (3 site codes), San Diego, Hokkaido, Hiroshima, Quebec, Massachusetts, North Carolina, Norway, Sweden, Netherlands, France (Med.), Croatia, Algeria | **Primary spatial dataset**: one study, one platform (HiSeq 2500), all coastlines |
| PRJNA887384 | 240 | 1.6 Tb | ~26x (median 6.7 Gb) | Bodega Harbor and Tomales Bay, California, 12 sites of 15–30, 2019 | **Fine-scale dataset**: parallel selection in adjacent bays |
| PRJNA891275 | 23 | 0.84 Tb | 100–275x | Atlantic Canada, Gulf of St Lawrence, James Bay, New England, Vancouver; one plant per site | Regional gradient, NW Atlantic and subarctic |
| PRJNA1237350 | 7 *Z. marina*, 1 *Z. pacifica*, 13 hybrids (Illumina); PacBio or ONT for 7 *Z. marina*, *Z. pacifica*, 1 hybrid | 0.70 Tb Illumina, 0.45 Tb long read | 17–230x | California, Crescent City to San Diego, 2021–2023 | **Truth set** (long and short reads from the same plants); Pacific assemblies |
| PRJNA887464 | 15 | 0.10 Tb | ~27x | Bodega Harbor common garden | Extra Bodega genotypes; links to phenotypes if published |
| PRJNA806459 | 12 | 0.26 Tb | ~85x | Two Bodega Harbor clones in culture | Ramet replicates |
| PRJNA557092, PRJNA972892, PRJNA575339 | 39 | 1.6 Tb | 50–1,300x | One Finnish clone (Baltic, 60.1°N) | Ramet replicates; low-salinity edge; somatic variation |
| PRJNA1025927 | 16 | 1.6 Tb | 85–900x | Estonia (3 sites), Kiel (Germany), 2020–2022 | Clonal lineages; Baltic |
| PRJNA1029757 | 2 | 0.45 Tb | ~860x | Kiel seedlings | Deep controls |
| PRJEB50028 | 41 | 0.22 Tb | ~19x | Norway, 2019 | Labelled WGA; see below |
| PRJNA41721, PRJNA701932 | reference clone | 0.70 Tb Illumina, 88 Gb PacBio | — | Finland | Reads behind the reference assemblies |

About 735 Illumina runs and 10.9 Tb of bases; 5.7 TB as gzipped FASTQ by ENA's
byte counts, an estimated 2–3 TB as CRAM.

**Excluded:** reduced-representation data (2b-RAD and RAD: PRJNA1043091 with
1,233 runs from Sweden and the Baltic, PRJEB108797 with 718 from France,
PRJNA1073956 with 449 from the USA), amplicons, and bisulfite sequencing
(PRJNA933356, PRJNA943356, PRJNA943354). None gives reliable depth or
breakpoints. The RAD sets are still useful for placing WGS sites in regional
population structure. **To check before use:** PRJEB50028 is labelled whole
genome amplification, which distorts depth; if that label is right it is used
for breakpoint-supported SVs and SNPs only. **Secondary:** RNA-seq (638 runs
across Zosteraceae) for testing whether copy number tracks expression.

### Other species

| Species | Data | Use |
|---|---|---|
| *Z. japonica* | ~330 individuals at ~27 Gb each in 16 population projects from China, Japan and Korea (PRJNA1129284–PRJNA1132576), plus 106 runs in PRJNA1344808; 9.8 Tb, about 7 TB of FASTQ | A second, intertidal species with its own latitudinal gradient. Would do for eelgrass what Pacific herring does for Atlantic herring. Out of scope until decided (section 8) |
| *Z. noltei* | 17 individuals, Germany (PRJNA1130684) | Too few sites for spatial tests |
| *Z. pacifica*, hybrids | PRJNA1237350 | Outgroup for polarising variants; hybrids kept out of population tests |

### References

| Assembly | Source | Level | Use |
|---|---|---|---|
| *Z. marina* v3.1 (Finnish clone; Ma et al. 2021) | JGI Phytozome genome 668 (`Zmarina_668_v3.1`), Unrestricted, fetched without login from JGI's public bundle directory at NERSC; not an NCBI assembly. Reads in PRJNA701932. The ORCAE address in the paper no longer answers | Chromosome (6 plus 304 scaffolds, 260.5 Mb), 21,483 genes | Primary reference for all samples |
| Organelles | NCBI: chloroplast NC_036014.1; mitochondrion NC_035345.1 (a 2023 two-chromosome version is OR336317.1, OR336318.1) | Complete | Decoys in the alignment reference |
| Zosma_marina.v.2.1 (GCA_001185155.1) | NCBI, annotated | Scaffold | Coordinate lookup for published loci only |
| laZosMari18 p1.1 and a1.1 (GCA_059996175.1, GCA_059996145.1) | NCBI, 2026-08; Canada | Scaffold, haplotype pair, no annotation | Second Atlantic-side haplotypes; pangenome |
| California assemblies (Moore et al. 2025): 7 *Z. marina*, 2 *Z. pacifica*, 1 hybrid as two haplotypes | Figshare, CC BY 4.0, no login (doi:10.6084/m9.figshare.28702679, .28710650, .28710710); not at NCBI | Chromosome-scale: Zmar913-Mar3, Zpac1022-Sio2, both hybrid haplotypes. Contig-level: the other six *Z. marina* and one *Z. pacifica*. All annotated (Helixer) | Pacific reference (Zmar913-Mar3); **truth set**; pangenome |

### Consequences for design

- **Individual genotypes are the primary unit.** The genome is small, so almost
  every sample is above 20x. Unlike herring there are no pools and no 2x
  samples; SVs can be called from breakpoints as well as depth, and genotyped
  per plant.
- **Eelgrass is clonal.** Ramets of one genet are not independent samples.
  Every analysis is run on one representative per genet, and the within-genet
  replicates are used to measure genotyping error.
- **The reference is from the Baltic, the youngest and least diverse end of
  the range.** Pacific plants will carry sequence the reference lacks. A
  single-reference analysis undercounts insertions and gene presence there, so
  a Pacific assembly and a small pangenome are part of the plan, not a stretch.
- **One study covers the whole range** (the JGI panel), so the main spatial
  contrasts are within a study. Everything else is a region nested inside it.

## 3. Methods

### 3.1 Metadata curation (do this first)

- Pull BioSample records for every run. The JGI panel's 201 projects carry
  site coordinates but no collection dates; fill site names, dates, tidal
  position and depth from the source paper's supplement.
- Resolve the three Bodega Bay site codes (BB, BBMa, BBMb), the labelled WGA
  in PRJEB50028, the 240 sample names in PRJNA887384 (site, tidal height,
  replicate), and what the 106 runs under one BioSample in PRJNA1344808 are.
- Environmental values per site from Bio-ORACLE or similar (sea surface
  temperature mean, maximum and range, salinity, light), plus anything
  measured by the source studies.
- Output: one `metadata/samples.tsv` that drives the workflow, with site,
  coordinates, region, genet ID (filled after 3.5), and an include/exclude
  column with reason.

### 3.2 Mirroring reads to gannet (ahead of any compute)

Identical to herring (`docs/fastq_mirror.md` there): nightly from cron on
**raven**, capped per night, from NCBI's open-data bucket with ENA as fallback,
each run checked against ENA's read and base counts, a `mirror_manifest.tsv`
ledger per project on gannet. Needs no Hyak time.

- The tool is vendored unchanged (`VENDORED_FROM_HERRING.md`). The JGI panel
  is 201 BioProjects with library strategy `OTHER`, so
  `data/mirror_projects.yaml` lists each of them and sets
  `library_strategies: [WGS, OTHER, WGA]`.
- The mirror takes paired Illumina runs only. The truth set's PacBio and ONT
  reads need a separate, small addition before phase 2.
- Order: truth set (PRJNA1237350) and the reference
  clone's reads, then the JGI panel, then PRJNA887384, then PRJNA891275 and
  the small California sets, then the clonal-lineage sets.
- Size: 5.7 TB of FASTQ. Long reads for the truth set add about 0.3 TB.

### 3.3 Alignment

- Reads are staged from the gannet mirror, never from ENA or NCBI:
  `fastp` → `bwa-mem2` → `samtools markdup` → CRAM, as in herring's
  `workflows/align`.
- All samples to v3.1 with the chloroplast and mitochondrial genomes in the
  reference, so organelle reads (a large share of plant libraries) and their
  nuclear insertions do not create false duplications. v3.1 already holds
  both as unanchored scaffolds (found 2026-12-01), so they are marked in
  `features/organelles.bed` rather than added again (docs/workflows.md).
- Samples above 60x are also downsampled to 40x for the population analyses,
  so depth does not track study. The full-depth CRAM is kept for the somatic
  question.
- Per-sample QC: mapping rate, nuclear depth after organelle reads are set
  aside, insert size, duplication, GC-bias curve, depth evenness, fraction of
  reads that are not eelgrass (epiphytes, bacteria, diatoms on field leaves),
  heterozygosity, and a ploidy and hybrid check from allele balance (the
  southern California hybrids are in the data).

### 3.4 Variant calling

- **Depth track:** `mosdepth` in 500 bp windows and per gene, all reads and
  MAPQ ≥ 20; GC correction and normalisation to single-copy BUSCO genes
  (herring's `copynumber` step); mappability mask from `genmap`. Eelgrass is
  repeat-rich, so the callable fraction of the genome is reported, not assumed.
- **Short-read SVs:** `delly` and `manta` for breakpoints, `CNVpytor` (or
  `cn.mops`) for depth, merged across callers and samples, then **regenotyped
  in every sample** (`graphtyper` or `paragraph`) so that absence is a call
  and not a missed detection.
- **Assembly-based SVs:** assemblies of the long-read plants aligned to v3.1
  (`minimap2`, `svim-asm` or `SyRI`), plus `sniffles2` on the long reads.
- **Pangenome tier:** a graph from v3.1, the Canadian haplotypes and the
  California assemblies (`minigraph-cactus`), with short-read genotyping of
  graph variants (`vg giraffe` or `PanGenie`). This is how insertions and
  genes absent from the Baltic reference get genotyped in Pacific samples.
- **Gene presence/absence and family copy number:** per gene, from depth over
  the gene and from the graph; for families collapsed in the reference,
  family-level copy number from total depth across paralogs.
- **Transposable element insertions:** deferred. They are probably most of the
  SV count, but they need their own caller and validation; counted from the
  assembly comparison only until the main catalogue is done.
- **SNPs** from the same alignments (`bcftools` or GATK; ANGSD is not needed
  at these depths) for genet assignment and the neutral baseline.

### 3.5 Clonality

- Assign every sample to a genet from pairwise SNP identity before any
  population analysis; one representative per genet goes forward (the highest
  depth, downsampled like the rest).
- Per-site genotypic richness from the source studies is kept as a covariate
  for the resilience question.

### 3.6 Validation

- **Truth set:** the seven California *Z. marina* with both long and short
  reads from one BioSample, and the reference clone. Call SVs from the
  assemblies, compare with short-read calls from the same plant, then
  downsample the short reads to 30x, 15x and 8x for sensitivity and false
  discovery by type and size. This fixes the size and depth thresholds.
- **Replicates:** ramets of one genet (Finnish clone, the two Bodega clones,
  Estonian and Kiel lineages) should give the same germline genotypes.
  Discordance among them is the genotyping error rate, measured across
  libraries, instruments and years. Herring had nothing like this.
- **Reference self-check:** the reference clone's own reads against v3.1
  should give no homozygous SVs; what they do give is assembly error or
  collapsed repeats, and goes into the mask.
- **Negative control:** BUSCO single-copy genes sit at copy number 2.
- There is no sex-linked region to use as a positive control (eelgrass is
  monoecious); published SV or CNV loci, if the literature review finds any,
  take that role.

### 3.7 Controlling batch effects

- The JGI panel is one batch across all coastlines, and PRJNA887384 is one
  batch across two bays. Spatial tests are run **within each of these first**.
- Overlap anchors the rest: Bodega Bay is in the JGI panel, PRJNA887384,
  PRJNA887464 and PRJNA806459; Tomales and San Diego are in two studies each.
  The same site sequenced by different studies gives the batch offset.
- Depth is equalised by downsampling (3.3); library type and instrument enter
  models as covariates.
- A candidate needs breakpoint or graph support, not depth alone, or
  replication in a second study.

### 3.8 Population analyses

- **Neutral baseline:** SNP-based structure, FST, a population covariance
  matrix, and a population tree or admixture graph.
- **Differentiation:** per-variant FST for genotyped SVs and V_ST for
  multi-allelic copy number, against the SNP distribution.
- **Environment association:** BayPass or RDA with the SNP covariance matrix
  against temperature, salinity and light. With 10–12 plants at each of 16
  sites, power is limited to variants with large frequency differences; this
  is stated up front and quantified by simulation on the real covariance
  matrix.
- **Replicated gradients:** warm versus cold ends compared separately on each
  coastline (San Diego to Alaska, Hiroshima to Hokkaido, North Carolina to
  Quebec, Algeria to northern Norway); a gene counts as parallel when it is an
  outlier on more than one, tested against permutation.
- **Fine scale:** Bodega versus Tomales and sites within each, where gene flow
  is high and history is shared, so differentiation is hard to explain by drift.
- **Salinity:** Baltic plants (Finland, Estonia, Kiel, plus Sweden's west
  coast from the panel) against Atlantic neighbours. Few genets, so this is
  descriptive: genes lost, gained or amplified in the Baltic.
- **Resilience measures per population:** SV heterozygosity, number of
  segregating SVs, gene presence/absence diversity, and load (SVs that delete
  or disrupt conserved genes), each against latitude, distance from the range
  centre, genotypic richness and SNP diversity.
- **Function:** GO and family enrichment; copy number against expression in
  the RNA-seq sets; candidate families compiled in the literature review.

## 4. Compute and storage

Same arrangement as herring and white-whale: **gannet holds everything, raven
feeds it, Hyak does bulk compute on the checkpoint partition and holds as
little as possible at any moment.**

### gannet: the single home for data

`/volume1/v1_web/project-zostera-copy`, served at
`https://gannet.fish.washington.edu/v1_web/project-zostera-copy/`. To be
created; free space to be rechecked (171 TB on 2026-10-23, before herring's
mirror).

| Path | Contents |
|---|---|
| `raw/<BIOPROJECT>/` | Mirrored FASTQ and `mirror_manifest.tsv` |
| `reference/<ASSEMBLY>/` | Genomes, annotation, bwa-mem2 indexes, mappability and BUSCO masks, organelle decoys |
| `alignments/<BIOPROJECT>/<sample>/` | CRAM, index, per-sample QC |
| `depth/<BIOPROJECT>/<sample>/` | mosdepth window and gene tracks |
| `evidence/<BIOPROJECT>/<sample>/` | Per-sample caller output (delly BCF, manta candidates, CNVpytor file, gVCF) |
| `assemblies/`, `graph/` | Truth-set assemblies; pangenome graph and indexes |
| `calls/` | Merged and genotyped SV sets, SNP sets, copy number matrices |

Nothing large is committed; the repo holds a manifest per output set (URL,
SHA-256, size). Expected footprint: 5.7 TB FASTQ, 2–3 TB CRAM, under 0.5 TB of
everything else, about 9 TB.

### Hyak klone: a rolling window, not a copy

Hyak never holds the dataset, only the batch being worked on. The rule is a
byte budget, not a habit:

- **Budget.** A fixed cap on staged input (proposed 250 GB of FASTQ, set in
  one config value) and on outputs waiting for upload. A stager admits the
  next samples only when the batch on disk plus the new ones fits under the
  cap. At ~2.3 GB per PRJNA887384 sample and ~10 GB per JGI sample that is
  roughly 25–100 samples in flight.
- **One pass per sample.** While a sample's CRAM is on Hyak, everything that
  needs it is produced: QC, depth tracks, the downsampled CRAM, per-sample SV
  evidence, gVCF. The sample is then uploaded to gannet, each file is checked
  against its SHA-256 on gannet, and only then are its FASTQ, CRAM and work
  directories deleted from Hyak.
- **A ledger decides, not the directory listing.** `staged → aligned →
  evidence → uploaded → verified → cleared` per sample, in a manifest in the
  repo's results area. A sample already `verified` is never restaged; a batch
  interrupted by preemption resumes from the ledger.
- **Cohort steps use small files.** Merging SV sites and joint SNP genotyping
  run from per-sample evidence (MB to low GB each), which fits on Hyak in
  full, or on raven.
- **Regenotyping needs reads again.** It reruns the same rolling window over
  the 40x CRAMs (about 3 GB each), restaged from gannet in batches under the
  same cap. Reading CRAM slices straight from gannet over HTTPS with htslib
  would avoid restaging; whether that is fast enough is a pilot measurement.
- **Nothing is the only copy on Hyak**, ever. Scrubbed storage is purged and
  checkpoint jobs are preempted; the design assumes both.

Settings carried over from herring unchanged: `ckpt-all`, account `srlab`,
every task capped at 4 h 30 min and retried; FASTQ split into chunks before
alignment (only the >100 Gb clonal runs need it here); work directory,
`NXF_TEMP` and logs on `/gscratch/srlab/$USER/zostera`; staged read-only FASTQ
on `/gscratch/scrubbed/$USER/zostera/raw`; read-sized intermediates on the
node's `/scr`; the Nextflow head job and the gannet transfers on a
non-preemptible node (`coenv compute`, then `srlab cpu-g2-mem2x`, then
`coenv cpu-g2`); head jobs submitted by a person because of 2FA. Klone needs
its own key to upload to gannet; reading works over HTTPS without one.

### raven and desktops

| Work | Where |
|---|---|
| Nightly FASTQ mirror to gannet | raven (cron) |
| Pilot runs and workflow debugging | raven (`raven` profile) |
| Truth-set assemblies, assembly comparison, pangenome graph, SV merging, BayPass | raven |
| Metadata curation, statistics, figures, writing | desktop |

Unmeasured: gannet → klone transfer rate, alignment cost per Gb (herring's
pilot will give both before this project needs them), and graph genotyping
cost per sample.

## 5. Phases

| Phase | Work | Deliverable |
|---|---|---|
| 0. Inventory | Data use terms per dataset (`docs/data_use.md`); metadata curation; literature review (eelgrass genome papers, the source study for each dataset, published SV/CNV loci, candidate gene families); build the reference bundles listed in `data/reference/genome_assemblies.yaml` | `metadata/samples.tsv`; reference list; candidate list |
| 0b. Mirror | Create the gannet directory; vendor `mirror-fastq` from herring with the project-list change; nightly mirror from raven | All included FASTQ on gannet with ledgers |
| 1. Pilot | Reference bundle with organelle decoys; ~40 samples spanning every study aligned on raven; one small study end to end on `ckpt-all` through the rolling window, including the clear step | Working workflow; cost per sample; proof that the Hyak budget holds |
| 2. Validation | Truth set from long reads; downsampling; ramet concordance; genet assignment | Sensitivity and FDR by type, size and depth; error rate; thresholds; genet table |
| 3. Scale-out | Alignment, depth and per-sample evidence, batch by batch | CRAMs, depth and evidence on gannet with manifests |
| 4. Catalogue | Merge, regenotype, pangenome genotyping, gene presence/absence | Genotyped SV and CNV catalogue (Q1) |
| 5. History | SNP baseline; SV differentiation against it | Q2 |
| 6. Local adaptation | Within the JGI panel, within Bodega/Tomales, then across studies; replicated gradients | Candidates with batch checks (Q3, Q4) |
| 7. Resilience and synthesis | Diversity and load per population; function; expression | Q5; manuscript figures |
| Stretch | Somatic SVs within clones (Q6); TE insertions; *Z. japonica* as a second species | |

Phases 1 and 2 gate the rest. If short reads cannot recover the truth-set
insertions through the graph, Pacific presence/absence results are limited to
deletions relative to v3.1 and to whole-gene depth.

## 6. Risks

- **Clonality inflates sample size.** Handled by genet assignment (3.5); some
  sites may reduce to a handful of genets.
- **Reference bias against Pacific plants.** Handled by the pangenome tier.
  The California assemblies are public, but only one *Z. marina* is
  chromosome-scale and all are from one coastline; the NW Pacific (Japan) and
  Alaska have no assembly.
- **Few plants per site** in the range-wide panel. Frequency-based tests have
  low power; conclusions rest on replicated gradients and large effects.
- **History mimics selection.** The Atlantic was colonised from the Pacific
  through bottlenecks, so warm-cold contrasts across oceans are confounded
  with ancestry. Gradients are tested within coastlines.
- **Batch confounded with region** outside the JGI panel. Addressed in 3.7.
- **Repeats.** Short-read SV calls in repeat-rich sequence are unreliable;
  the mask and truth-set FDR decide what is reported.
- **Whole-genome amplification and very uneven depth** in some sets; such
  samples are kept out of depth-based calls.
- **Non-eelgrass DNA** in field leaf samples lowers effective depth; measured
  in QC.
- **Incomplete metadata.** No collection dates for the JGI panel and no
  coordinates for PRJNA891275 on ENA; recoverable from papers or not used for
  environment tests.
- **Hyak storage and preemption.** The rolling window (section 4) bounds the
  first; chunked, idempotent tasks bound the second.

## 7. Data use and acknowledgments

Full account in `docs/data_use.md`. In short:

- **JGI data** (the v3.1 reference and the 201-plant resequencing panel) come
  under JGI's Data Usage Policy. Both are past its restrictions: the reference
  belongs to a 2012 proposal, was published in 2021, and is marked
  Unrestricted by JGI; the panel has been public since 2019. Genome-wide
  analyses are therefore open and a copy may be kept on gannet. Any
  publication carries JGI's acknowledgment sentence, cites Phytozome and the
  genome papers, and is reported to JGI.
- **California assemblies** are CC BY 4.0: cite the paper and Figshare DOIs.
- **Canadian assemblies** are under the Canadian BioGenome Project's release
  policy, not yet read. Until it is, they are used only as extra haplotypes
  in the pangenome and no genome-wide description of them is published.
- **All other reads** are unrestricted INSDC data; each source study is cited.
- gannet's `v1_web` is public, so anything staged there is redistributed.
  Bundles carry a `DATA_USE.txt`; data still under a reservation must not go
  there.

## 8. Decisions needed

1. Whether *Z. japonica* is in scope. Recommended: stretch. It adds about
   7 TB to the mirror and needs its own reference, and the *Z. marina* plan
   stands without it.
2. The Hyak budget (proposed 250 GB staged at once). Smaller is safer and
   slower; the pilot will show what the lab fileset tolerates.
3. Whether to mirror the deep clonal-lineage sets in full (1.9 TB of FASTQ for
   57 samples of a few genets) or only enough ramets per genet
   for replicate checks. Recommended: in full, last in the queue, since the
   somatic question needs the depth.
4. Whether to contact the data generators early about metadata gaps, the
   unreleased assemblies, and overlap with their own plans.
