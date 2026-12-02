# Code adapted from project-herring-copy

This project vendors code from
[project-herring-copy](https://github.com/sr320/project-herring-copy), which
vendored most of it from
[project-white-whale](https://github.com/RobertsLab/project-white-whale)
(MIT, Copyright (c) 2026 Roberts Lab, University of Washington). Each entry
names the source file and the herring commit that last changed it, so a fix in
either project can be carried across by hand. The checkout copied from was at
`3a233de`.

In every file `herring` became `zostera` (package, command, `ZOSTERA_*`
variables). Other changes:

| Here | Herring source | Commit | Changes |
|---|---|---|---|
| `src/zostera/mirror.py` (`zostera mirror-fastq`) | `src/herring/mirror.py` | `e1bcf66` | None |
| `src/zostera/ena.py` | `src/herring/ena.py` | `20fcdf6` | Expected taxa 29655, 419131, 3410003 |
| `src/zostera/net.py`, `checksums.py`, `paths.py` | same names | `20fcdf6` | None |
| `src/zostera/cli.py` | `src/herring/cli.py` | `4267ba9` | `mirror-fastq`, `fetch-reference` and `build-dashboard`; `fetch-reference` reports the source and JGI file status; `build-dashboard` reads ENA and gannet with several requests at once (214 projects) |
| `src/zostera/reference.py` (`zostera fetch-reference`) | `src/herring/reference.py` | `9f6afdf` | New: `figshare` and `jgi_phytozome` sources read from files registered per assembly, a GFF3 feature reader, bundles named by `assembly_id` when there is no NCBI accession, an authenticated download that keeps the token on JGI's host, a `public_mirror` for JGI files that needs no login, and a `DATA_USE.txt` notice per bundle. NCBI path unchanged |
| `tests/test_reference.py` | same path | `9f6afdf` | NCBI tests kept on a fixture registry; Figshare, JGI and GFF3 tests added |
| `tests/test_mirror.py`, `tests/test_net.py` | same paths | `e1bcf66`, `20fcdf6` | Fixture taxon; first configured project |
| `data/data_host.yaml` | same path | `20fcdf6` | This project's directory on gannet; layout adds evidence, assemblies and graph |
| `docs/fastq_mirror.md` | same path | `e1bcf66` | Eelgrass run selection and sizes |
| `src/zostera/dashboard.py` (`zostera build-dashboard`) | `src/herring/dashboard.py` | `2a0881a` | Three taxa (*Z. marina*, *Z. pacifica*, hybrid) for two herring species; JGI's 201 single-plant BioProjects rolled into one row with a row per site; plants (BioSamples) counted beside runs; the sampling-through-time chart replaced by sites by latitude on each coastline |
| `site/index.html` | same path | `2a0881a` | Text, taxa, the panel's site rows and the coastline chart |
| `.github/workflows/pages.yml` | same path | `2a0881a` | Command name |
| `tests/test_dashboard.py` | same path | `2a0881a` | Rewritten on an eelgrass fixture: panel roll-up, sites and coastlines |
| `pyproject.toml`, `.gitignore` | same paths | `4267ba9`, `9f6afdf` | Name and description; numpy dropped until a step needs it |

Not vendored yet: the reference workflow (`workflows/reference`),
alignment (`samplesheet`, `workflows/align`, `modules/`, `config/base.config`),
and the copy number step. They come with the pilot (PLAN.md
phase 1), once the v3.1 reference is located and herring's own pilot has
settled them.

When vendoring more, add a row with the herring commit
(`git -C <herring checkout> log -1 --format=%h -- <file>`).
