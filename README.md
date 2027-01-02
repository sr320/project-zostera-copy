# project-zostera-copy

Copy number and structural variation in eelgrass (*Zostera marina*) from public genomic data, for questions of local adaptation and resilience.

- [PLAN.md](PLAN.md): aims, datasets, methods, compute and storage.
- [docs/fastq_mirror.md](docs/fastq_mirror.md): mirroring the reads to gannet from raven (`zostera mirror-fastq`).
- [data/mirror_projects.yaml](data/mirror_projects.yaml): the BioProjects mirrored, in order. [data/data_host.yaml](data/data_host.yaml): where files live on gannet. [data/phases.yaml](data/phases.yaml): where each phase stands.
- [docs/reference.md](docs/reference.md): fetching a reference bundle from JGI, Figshare or NCBI (`zostera fetch-reference`).
- [docs/workflows.md](docs/workflows.md): the reference, align, variant-calling, and assembly truth-set workflows (`workflows/`, `zostera samplesheet`, `zostera call-samplesheet`, `zostera genets`, `zostera truthset-samplesheet`), how organelle reads are handled, downsampling high-depth plants, and the raven pilot.
- [docs/qc.md](docs/qc.md): one row of alignment QC per plant (`zostera qc`). [docs/copynumber.md](docs/copynumber.md): depth to copy number (`zostera copynumber`).
- [data/reference/genome_assemblies.yaml](data/reference/genome_assemblies.yaml): the reference and comparison assemblies, with where each file is and its MD5.
- [docs/data_use.md](docs/data_use.md): the terms each dataset comes under, and the acknowledgments any publication owes.
- [docs/samples.md](docs/samples.md): the sample table, `metadata/samples.tsv` (`zostera samples`): one row per mirrored run, with site, coordinates, region and expected genet for each of the 615 plants.
- [docs/candidates.md](docs/candidates.md): published SV/CNV positive controls and curated candidate gene families (`data/candidates.yaml`, `metadata/candidate_genes.tsv`, `zostera candidates`), plus Bio-ORACLE site environmental layers (`metadata/site_environment.tsv`, `zostera environment`).
- `metadata/ena-runs-*.tsv`: every Zosteraceae run on ENA, queried 2026-12-01.
- [VENDORED_FROM_HERRING.md](VENDORED_FROM_HERRING.md): code taken from project-herring-copy.

```bash
pip install -e ".[dev]"
```

```bash
pytest
```
