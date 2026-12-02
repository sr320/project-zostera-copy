# Reference bundles

`zostera fetch-reference` fetches one assembly registered in
`data/reference/genome_assemblies.yaml`, checks every file against the MD5 its
host publishes, and derives the small files alignment and depth need. The
index, masks and window tracks are built afterwards by `workflows/reference`
([workflows.md](workflows.md)).

A bundle is a directory, `$ZOSTERA_REFERENCE/<NAME>/` (default
`data/reference/<NAME>/`, not committed): the NCBI accession for an NCBI
assembly, the `assembly_id` otherwise.

| File | Contents |
|---|---|
| `genomic.fna` | Genome FASTA |
| `genomic.gff3` | Annotation as published (`genomic.gtf` from RefSeq) |
| `chrom.sizes` | Sequence name and length |
| `features/genes.bed`, `features/exons.bed` | BED6 per gene and per exon |
| `features/organelles.bed` | The organelle sequences, named by compartment ([workflows.md](workflows.md#organelles)) |
| `gene_info.tsv` | Gene id, symbol, description, position |
| `reference_provenance.json` | Sources, checksums, derivation rules |
| `DATA_USE.txt` | The source's terms and the acknowledgment it asks for ([data_use.md](data_use.md)) |

## Sources

| `source:` | Assemblies | Login | How files are found |
|---|---|---|---|
| `jgi_phytozome` | *Z. marina* v3.1, the primary reference | None through the public mirror; JGI token otherwise | The files registered under the assembly, looked up in JGI's list for the Phytozome genome |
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

```bash
zostera fetch-reference
```

No login is needed. JGI's file list (public) gives each file's name, size and
MD5; the files themselves come from JGI's public Phytozome bundle directory at
NERSC, registered as `public_mirror`
(<https://portal.nersc.gov/cfs/plant/phytozome_bundle/Zmarina/>), and each is
checked against JGI's MD5 before use.

Four files are taken: `Zmarina_668_v2.0.fa.gz` (the genome: the release's
readme gives assembly version v2.0 and annotation version v3.1),
`Zmarina_668_v3.1.gene_exons.gff3.gz`, the readme and the data release policy.

Built on 2026-12-01: 260.5 Mb in 310 sequences (Chr01–Chr06 hold 219.3 Mb;
`scaffold_7` is another 9.1 Mb), 21,483 genes and 107,300 exons, as the paper
reports. Gene names are Phytozome's locus names (`Zosma01g00010`).

If the NERSC directory goes away, remove `public_mirror` from the registry.
The fetch then uses JGI's download API, which needs a JGI account: set
`ZOSTERA_JGI_TOKEN` to your JGI API token in your own shell (it is sent only
to JGI's download host and never written to the bundle), or download the
files in a browser from
<https://data.jgi.doe.gov/refine-download/phytozome?organism=Zmarina> and put
them in the bundle directory under JGI's names. That route has not been tried
with a real token.

## Checked and not checked

- Two real bundles have been built, each matching an independent count of
  exons from its GFF3: v3.1 from JGI's files (above) and Zmar913-Mar3 from
  Figshare (217.5 Mb in 239 sequences, 20,011 genes, 124,222 exons). So the
  GFF3 reader works on both Phytozome's and Helixer's files.
- JGI's token-authenticated download has not been tried.
- v3.1 already holds its chloroplast and mitochondrion as scaffolds, so no
  organelle decoys are added to it; the scaffolds are named in
  `features/organelles.bed`. Appending decoys (`organelle_decoys: true`) is
  tested on fixtures only; no registered assembly uses it.
