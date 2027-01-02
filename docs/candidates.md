# Candidate gene families and published SV/CNV positive controls

Eelgrass (*Zostera marina*) is monoecious and has no sex-linked region to serve
as a CNV positive control (PLAN.md 3.6). This document summarizes the published
and internal structural-variant controls and the 13 curated gene families
(`data/candidates.yaml`) mapped onto `Zmarina_668_v3.1` (`metadata/candidate_genes.tsv`,
181 unique genes across 5 functional axes).

Rebuilding and checking the tables:

```bash
zostera candidates --fetch --check
zostera environment --fetch --check
```

## Published and internal SV/CNV positive controls

| Control ID | Type | Region / loci (`Zmarina_668_v3.1`) | Populations | Source |
|---|---|---|---|---|
| `chr01_california_inversion` | Inversion | `Chr01` (exact breakpoints to be called from California assemblies in Phase 2) | Southern & Central California (`Zmar913-Mar3`, `Zmar912-Mar1.hap1`, `Zmar1017-Elk1`); absent in Finland `v3.1`, Northern CA, and *Z. pacifica* | Moore et al. 2025 (*Nature Plants* 11:2409, doi:10.1038/s41477-025-02142-2), Fig. 2c |
| `chr05_hemc_tandem_duplication` | Tandem duplication | `Chr05`: `Zosma05g19830` (`21,662,276–21,663,228`, `+`) & `Zosma05g19920` (`21,743,321–21,746,716`, `+`) (`PF01379`, *HEMC* / porphobilinogen deaminase) | Two copies with *Hap2-pacifica* expression bias in Moore et al. 2025; note `v3.1` also contains two `Chr05` `PF01379` loci ~80 kb apart | Moore et al. 2025 (*Nature Plants* 11:2409, doi:10.1038/s41477-025-02142-2) |
| `chr06_angso_somatic_deletion_candidate` | Deletion (candidate) | `Chr06`: `Zosma06g19120` (`20,604,360–20,605,372`, `+`) & `Zosma06g19130` (`20,605,763–20,607,031`, `+`) | `PRJNA557092` Finland clone `Module_19, 20, 21, 23` (and partly `22, 24`) | Batch 28 copy-number QC ([batch_log.md](batch_log.md)) |

## Curated candidate gene families (PLAN.md 1, 3.8)

PFAM domains are matched across all transcripts of each locus in Phytozome's
`Zmarina_668_v3.1.P14.annotation_info.txt.gz` and joined to coordinates from
`data/reference/Zmarina_668_v3.1/gene_info.tsv`. Note that comparative seagrass
studies show marine adaptation often involves **contraction or regulatory
tuning** rather than large gene-family expansion (Olsen et al. 2016; Moore et
al. 2025), so tests should evaluate both losses/deletions and gains.

| Axis | Family | PFAM(s) | `v3.1` genes | Biological rationale / key citations |
|---|---|---|---:|---|
| `heat_response` | `hsf` | `PF00447` | 11 | Heat shock transcription factors (Olsen et al. 2016; Ma et al. 2021) |
| `heat_response` | `hsp70` | `PF00012` | 10 | HSP70 chaperones (Marín-Guirao et al. 2016; Schiebelhut et al. 2023) |
| `heat_response` | `hsp90` | `PF00183` | 8 | HSP90 chaperones (Marín-Guirao et al. 2016) |
| `heat_response` | `hsp20_shsp` | `PF00011` | 11 | Small heat shock proteins (Olsen et al. 2016; Schiebelhut et al. 2023) |
| `osmoregulation` | `na_h_exchanger` | `PF00999` | 29 | Na+/H+ exchangers (`SOS1`/`NHX`) (Olsen et al. 2016) |
| `osmoregulation` | `hkt_trkh` | `PF02386` | 3 | High-affinity K+/Na+ transporters (`HKT`/`TrkH`) (Olsen et al. 2016) |
| `osmoregulation` | `aquaporin_mip` | `PF00230` | 25 | Aquaporins / major intrinsic proteins (Olsen et al. 2016) |
| `osmoregulation` | `sulfotransferase` | `PF00685` | 12 | Sulfated cell-wall polysaccharide biosynthesis (Olsen et al. 2016) |
| `osmoregulation` | `carbonic_anhydrase` | `PF00194`, `PF00484` | 9 | Alpha- and beta-carbonic anhydrases for marine DIC/HCO₃⁻ uptake (Olsen et al. 2016) |
| `light_harvesting` | `lhca_lhcb` | `PF00504` | 26 | Chlorophyll *a/b*-binding light-harvesting complexes (Olsen et al. 2016; Moore et al. 2025) |
| `light_harvesting` | `chlorophyll_heme_biosynthesis` | `PF01379`, `PF00745` | 4 | *HEMC* (`Zosma05g19830`, `Zosma05g19920`) & *HEMA* (`Zosma05g30670`, `Zosma06g30810`) (Moore et al. 2025) |
| `flowering_time` | `pebp_ft_tfl1` | `PF01161` | 13 | All 13 *Z. marina* PEBP florigen/antiflorigen genes including `ZmaFT2`, `ZmaFT4`, `ZmaFT9`, `ZmaTFL1a` (Nolan et al. 2025, 2026) |
| `pathogen_defense` | `nlr_nb_arc` | `PF00931` | 20 | NB-ARC / NLR immune receptors; contracted marine repertoire (Olsen et al. 2016) |

## How these tables feed downstream phases

- **Phase 2 (Validation):** `chr01_california_inversion` and `chr05_hemc_tandem_duplication` provide known assembly-supported SV/CNV anchors when benchmarking `minimap2` + `svim-asm`/`SyRI` and short-read callers on the California truth set.
- **Phase 6 (Local adaptation):** `metadata/site_environment.tsv` provides Bio-ORACLE v3.0 baseline SST (`mean`, `min`, `max`, `range`), salinity, PAR, and diffuse attenuation (`kdpar`) for all 84 located `(dataset, site)` entries for BayPass/RDA models.
- **Phase 7 (Resilience & synthesis):** `metadata/candidate_genes.tsv` supports targeted enrichment, copy-number vs. expression checks, and gene-family loss/amplification tests across thermal, salinity, light, and range-edge gradients.
