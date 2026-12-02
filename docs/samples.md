# The sample table

`metadata/samples.tsv` has one row per mirrored run: 729 runs from 615 plants
in 214 BioProjects. Runs of one plant share a `sample_id`. It is built, not
edited by hand:

```bash
zostera samples
```

```bash
zostera samples --check
```

`--check` exits 1 if the committed table is not what the inputs give. `--fetch`
asks NCBI and ENA for the BioSample records again and writes a new
`metadata/biosample-attributes-<date>.tsv` first; without it no network is used.

## Inputs

- `metadata/ena-runs-*.tsv`, filtered exactly as the mirror filters
  (`data/mirror_projects.yaml`).
- `metadata/biosample-attributes-2026-12-01.tsv`: every attribute of each of the
  615 BioSamples, as registered, one line per attribute. SAMN records are from
  NCBI. The 41 SAMEA records (PRJEB50028) are from ENA: NCBI's efetch reads the
  digits of a SAMEA accession as one of its own record numbers and returns an
  unrelated sample.
- The per-study rules in `src/zostera/samples.py` (`describe`). Each study names
  its plants differently, so site, tidal position and expected genet are read
  from a different attribute in each. A change to how a study is read belongs
  there, followed by `zostera samples`.

## Columns

| Column | Meaning |
|---|---|
| `sample_id` | The submitter's name for the plant, made path-safe. Prefixed with the BioProject where two plants would share a name ignoring case (the colour-named plants of PRJNA887464 and PRJNA972892) |
| `sample_accession`, `bioproject`, `run_accession` | As registered |
| `dataset`, `role` | Short label for the study, and `truth_set`, `reference_clone`, `population` or `clonal` |
| `species`, `tax_id` | As registered: 601 *Z. marina*, 13 hybrids, 1 *Z. pacifica* |
| `site`, `site_name` | Site code and the registered place name |
| `source_group` | The submitter's own grouping where there is one: bay (PRJNA887384), ecotype (PRJNA891275), treatment (PRJNA575339) |
| `country`, `region` | Region is the ocean basin: NE Pacific, NW Pacific, NW Atlantic, NE Atlantic, Baltic, Mediterranean |
| `lat`, `lon` | Decimal degrees as registered; empty where none is registered |
| `collection_date` | As registered; empty for 295 of 615 plants |
| `tidal_position` | Upper or lower intertidal (PRJNA887384 only) |
| `expected_genet` | The clone a plant is said to belong to by its study. A claim to test, not a result |
| `genet_id` | Empty until clonality is called from the data (PLAN.md 3.5) |
| `base_count`, `run_depth_x`, `sample_depth_x` | Registered bases, and bases / 260.5 Mb for the run and for all runs of the plant. Nominal: not mapped depth |
| `include`, `exclude_reason` | `zostera mirror-fastq` mirrors exactly the runs marked `yes` |
| `notes` | What is uncertain about the row, and where a value is a reading of sample names |

## What the table shows

| Dataset | Plants | Runs | Sites | Nominal depth |
|---|---|---|---|---|
| `jgi_range_wide` (201 BioProjects) | 201 | 299 | 18 | 23–107x |
| `bodega_tomales` (PRJNA887384) | 240 | 240 | 14 | 14–41x |
| `norway` (PRJEB50028) | 41 | 41 | 10 | 12–32x |
| `canada_atlantic` (PRJNA891275) | 23 | 23 | 23 | 100–277x |
| `california_truth_set` (PRJNA1237350) | 21 | 21 | 9 | 16–230x |
| `bodega_common_garden` (PRJNA887464) | 15 | 15 | 1 | 20–33x |
| Clonal sets (5 BioProjects) | 69 | 72 | 8 | 30–1,400x |
| Reference clone (2 BioProjects) | 5 | 18 | 1 | 56–1,160x |

One run is excluded: SRR21814109 (plant B_WP37S, PRJNA887384) is registered
with 6,300 bases. That leaves 239 plants in that study and 728 runs to mirror.

## Open questions

These are recorded in `notes` and not resolved by anything registered:

- **JGI panel sites.** There are 18 site groups, not 16: BB, BBMa and BBMb share
  one coordinate in Bodega Bay, and the plants named ZM come from six sites told
  apart only by locality. WAS is registered as Oregon but its coordinates are in
  Willapa Bay, Washington. No plant has a collection date. The source paper's
  supplement is needed for all of this.
- **Algeria.** Eleven ZM plants are registered at 37.01 N 7.49 E, Algeria. That
  is worth checking against the source paper before it is used as a site.
- **PRJNA891275** has no coordinates; only a place name and the submitter's
  ecotype. Region is taken from the ecotype.
- **PRJEB50028** is registered as WGA. Its sample records say only "Illumina
  paired end". Whether it was whole-genome amplified is still not known.
- **Expected genets.** PRJNA806459's two clones are read from the G and R
  prefixes of the sample names. Whether the two Ängsö sets (PRJNA557092,
  PRJNA972892) are one genet, and whether the v1 and v3.1 reference reads are,
  is not registered. The 12 mesocosm replicates of hybrid ZmarH1102 may be one
  genet.
- **PRJNA41721** has 16 runs over 3 BioSamples of the reference clone; library
  types (some may be mate-pair) are not in the table.
- **Not in the table:** environmental values per site (PLAN.md 3.1), and the
  long reads of the truth set.
