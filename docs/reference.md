# Reference bundles

`zostera fetch-reference` fetches one assembly registered in
`data/reference/genome_assemblies.yaml`, checks every file against the MD5 its
host publishes, and derives the small files alignment and depth need. The
index, masks and window tracks are built afterwards by a workflow that is not
vendored yet (PLAN.md phase 1).

A bundle is a directory, `$ZOSTERA_REFERENCE/<NAME>/` (default
`data/reference/<NAME>/`, not committed): the NCBI accession for an NCBI
assembly, the `assembly_id` otherwise.

| File | Contents |
|---|---|
| `genomic.fna` | Genome FASTA |
| `genomic.gff3` | Annotation as published (`genomic.gtf` from RefSeq) |
| `chrom.sizes` | Sequence name and length |
| `features/genes.bed`, `features/exons.bed` | BED6 per gene and per exon |
| `gene_info.tsv` | Gene id, symbol, description, position |
| `reference_provenance.json` | Sources, checksums, derivation rules |
| `DATA_USE.txt` | The source's terms and the acknowledgment it asks for ([data_use.md](data_use.md)) |

## Sources

| `source:` | Assemblies | Login | How files are found |
|---|---|---|---|
| `jgi_phytozome` | *Z. marina* v3.1, the primary reference | JGI token to download | The files registered under the assembly, looked up in JGI's list for the Phytozome genome |
| `figshare` | The California assemblies | None | The files registered under the assembly, looked up in the Figshare article its DOI names |
| `ncbi` | Canadian haplotype pair, v2.1 | None | NCBI's directory listing and `md5checksums.txt`; genome only for GenBank assemblies |

For JGI and Figshare the registry holds each file's name, size and MD5. If the
host's current listing differs, the fetch stops and says the file was replaced
upstream.

## Commands

See what would be fetched. This reads listings only and needs no login:

```bash
zostera fetch-reference --plan
```

```bash
zostera fetch-reference --plan --assembly Zmar913-Mar3
```

Fetch a California assembly (about 70 MB):

```bash
zostera fetch-reference --assembly Zmar913-Mar3
```

Re-verify a bundle against its provenance:

```bash
zostera fetch-reference --check --assembly Zmar913-Mar3
```

## The primary reference, from JGI

JGI serves these files only to a logged-in account (free). Two ways:

1. Set `ZOSTERA_JGI_TOKEN` to your JGI API token in your own shell, then run
   `zostera fetch-reference`. The token is sent only to JGI's download host,
   is dropped if JGI redirects elsewhere, and is not written to the bundle.
   Keep it out of the repo and out of cron lines that get committed.
2. Download the files in a browser from
   <https://data.jgi.doe.gov/refine-download/phytozome?organism=Zmarina>, put
   them in the bundle directory under JGI's names, and run
   `zostera fetch-reference`. A file there with the registered MD5 is used as
   it is; `--plan` lists the names and MD5s.

The four files are `Zmarina_668_v2.0.fa.gz` (the genome: JGI's assembly
version is 2.0 although the release is called v3.1),
`Zmarina_668_v3.1.gene_exons.gff3.gz`, the readme and the data release policy.
JGI marks a file `PURGED` when it has gone to tape; the fetch then stops and
asks you to request it from the portal.

## Not checked yet

- One real bundle has been built: Zmar913-Mar3 from Figshare on 2026-12-01
  (217.5 Mb in 239 sequences, six chromosomes holding 210.8 Mb; 20,011 genes
  and 124,222 exons, the exon count matching an independent count from the
  GFF3). So the Figshare path and the GFF3 reader work on Helixer's files.
  Phytozome's GFF3 has not been read yet; the first JGI fetch is that test.
- The form of JGI's `Authorization` header (`Bearer <token>`) has not been
  tried with a real token; if JGI refuses it, the error says so.
- Organelle decoys are not added to the bundle here; that belongs to the
  reference workflow.
