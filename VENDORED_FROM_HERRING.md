# Code adapted from project-herring-copy

This project vendors code from
[project-herring-copy](https://github.com/sr320/project-herring-copy), which
vendored most of it from
[project-white-whale](https://github.com/RobertsLab/project-white-whale)
(MIT, Copyright (c) 2026 Roberts Lab, University of Washington). Each entry
names the source file and the herring commit that last changed it, so a fix in
either project can be carried across by hand. The checkout copied from was at
`3a233de` for the mirror and reference code, and at `fb9f07c` for the
workflows.

In every file `herring` became `zostera` (package, command, `ZOSTERA_*`
variables). Other changes:

| Here | Herring source | Commit | Changes |
|---|---|---|---|
| `src/zostera/mirror.py` (`zostera mirror-fastq`) | `src/herring/mirror.py` | `e1bcf66` | `read_count_per_mate` projects (PR #47); a run's ENA partials removed once NCBI's copy is published (PR #48); each run reserves its peak disk on staging and `--tmp` and is left for a later night below `--min-free-gb` |
| `src/zostera/ena.py` | `src/herring/ena.py` | `20fcdf6` | Expected taxa 29655, 419131, 3410003 |
| `src/zostera/net.py`, `checksums.py`, `paths.py` | same names | `20fcdf6` | None |
| `src/zostera/cli.py` | `src/herring/cli.py` | `4267ba9` | `mirror-fastq`, `fetch-reference` and `build-dashboard`; `fetch-reference` reports the source and JGI file status; `build-dashboard` reads ENA and gannet with several requests at once (214 projects) |
| `src/zostera/reference.py` (`zostera fetch-reference`) | `src/herring/reference.py` | `9f6afdf` | New: `figshare` and `jgi_phytozome` sources read from files registered per assembly, a GFF3 feature reader, bundles named by `assembly_id` when there is no NCBI accession, an authenticated download that keeps the token on JGI's host, a `public_mirror` for JGI files that needs no login, and a `DATA_USE.txt` notice per bundle. NCBI path unchanged |
| `tests/test_reference.py` | same path | `9f6afdf` | NCBI tests kept on a fixture registry; Figshare, JGI and GFF3 tests added |
| `tests/test_mirror.py`, `tests/test_net.py` | same paths | `e1bcf66`, `20fcdf6` | Fixture taxon; first configured project; tests for the mirror changes above, on a fake disk |
| `data/data_host.yaml` | same path | `20fcdf6` | This project's directory on gannet; layout adds evidence, assemblies and graph |
| `docs/fastq_mirror.md` | same path | `e1bcf66` | Eelgrass run selection and sizes |
| `src/zostera/dashboard.py` (`zostera build-dashboard`) | `src/herring/dashboard.py` | `2a0881a` | Three taxa (*Z. marina*, *Z. pacifica*, hybrid) for two herring species; JGI's 201 single-plant BioProjects rolled into one row with a row per site; plants (BioSamples) counted beside runs; the sampling-through-time chart replaced by sites by latitude on each coastline |
| `site/index.html` | same path | `2a0881a` | Text, taxa, the panel's site rows and the coastline chart |
| `.github/workflows/pages.yml` | same path | `2a0881a` | Command name |
| `tests/test_dashboard.py` | same path | `2a0881a` | Rewritten on an eelgrass fixture: panel roll-up, sites and coastlines |
| `pyproject.toml`, `.gitignore` | same paths | `4267ba9`, `9f6afdf` | Name and description |
| `src/zostera/reference.py` organelles (`organelle_scaffold_rows`, `fetch_organelles`, `write_decoys`) | none | | New: organelle scaffolds already in an assembly are named in `features/organelles.bed`; decoys are appended as `alignment.fna` only for an assembly registered with `organelle_decoys: true`; provenance names `alignment_fasta` |
| `src/zostera/samplesheet.py`, `src/zostera/cli.py` (`zostera samplesheet`) | `src/herring/samplesheet.py`, `src/herring/cli.py` | `9f6afdf`, `4267ba9` | Plants and included runs from `metadata/samples.tsv` instead of ENA's sample alias; one sheet can span BioProjects (`--accession` repeatable, `--dataset`), with ENA and gannet read several at once |
| `tests/test_samplesheet.py` | same path | `9f6afdf` | Rewritten on a sample-table fixture |
| `config/base.config` | same path | `9f6afdf` | Default assembly `Zmarina_668_v3.1`; this project's gannet URL; `ZOSTERA_*` variables |
| `workflows/reference/`, `modules/reference.nf` | same paths | `9f6afdf` | FASTA from the bundle's `alignment_fasta`; 500 bp windows (PLAN.md 3.4); BUSCO `liliopsida_odb10`; memory scaled to a 260 Mb genome |
| `workflows/align/`, `modules/align.nf` | same paths | `405298c`, `3a233de`, `fb9f07c` | FASTA from `alignment_fasta`, and the index checked against it; 500 bp windows; `samtools idxstats` added to SAMPLE_STATS for the organelle share; bwa-mem2 memory 24 GB |
| `bin/pull-images.sh`, `assets/NO_FILE` | same paths | `4496df2`, `9f6afdf` | None |
| `tests/fixtures/make_workflow_fixtures.py`, `.github/workflows/nextflow.yml` | same paths | `9f6afdf` | A 5 kb chloroplast scaffold carrying a quarter of each library's reads, and its `organelles.bed`; CI also checks an idxstats file |
| `docs/workflows.md` | same path | `fb9f07c` | Rewritten for eelgrass: organelles, the JS201 pilot on raven, QC and copy number steps |
| `src/zostera/copynumber.py`, `src/zostera/cli.py` (`zostera copynumber`) | `src/herring/copynumber.py`, `src/herring/cli.py` | `4267ba9` | 500 bp windows and a 201-window regional GC span (about 100 kb); sequences in `features/organelles.bed` masked; sequence lengths from `genomic.fna.fai` when there is no `chrom.sizes`; a clear error when no window passes the mask; `--min-chrom-len`; the assembly named as the align workflow names files (`bundle_name`, or the `--reference-dir` folder) |
| `tests/test_copynumber.py` | same path | `4267ba9` | 500 bp windows; an organelle scaffold that must be masked; simulated gene depth is the mean over the gene's windows, as mosdepth reports it (herring's fixture took the first window's GC only, and passed by luck of the random draw) |
| `docs/copynumber.md` | same path | `4267ba9` | Rewritten for eelgrass; herring's results kept as what to check for |
| `modules/align.nf` (`NUCLEAR_DEPTH`, `DOWNSAMPLE`), `workflows/align/` downsampling | none | | New: plants above 60x measured nuclear depth get a 40x CRAM, and an optional ladder of depths for validation |
| `src/zostera/alignqc.py`, `src/zostera/cli.py` (`zostera qc`), `tests/test_alignqc.py`, `docs/qc.md` | none | | New: one row per plant from fastp, flagstat, stats, markdup, idxstats and mosdepth, with the organelle share and plant metadata |
| `pyproject.toml` | same path | `4267ba9` | numpy back, for copy number |

When vendoring more, add a row with the herring commit
(`git -C <herring checkout> log -1 --format=%h -- <file>`).
