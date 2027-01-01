# Data use terms and acknowledgments

Every dataset this project uses is public, but not all on the same terms.
This page records which terms apply to what, what they oblige us to do, and
what has to appear in any publication. Checked 2026-12-01; recheck before
submitting anything.

## Summary

| Data | Terms | Status for us | What we owe |
|---|---|---|---|
| *Z. marina* v3.1 reference (JGI Phytozome genome 668) | JGI Data Usage Policy, proposals accepted before November 2018 | **Unrestricted** | JGI acknowledgment; cite Phytozome and the genome papers; tell JGI on publication |
| JGI range-wide resequencing panel (201 BioProjects, PRJNA4562xx–PRJNA4632xx) | JGI Data Usage Policy (CSP 502951) | **Unrestricted (CSP 502951, published 2023)** | JGI acknowledgment; cite Yu et al. 2023 and proposal DOI |
| California assemblies (Figshare) | CC BY 4.0 | Free to use and redistribute with attribution | Cite Moore et al. 2025 and the Figshare DOIs |
| Canadian haplotype pair (laZosMari18) and its reads (`PRJNA1247564`) | Canadian BioGenome Project Open Data Release Policy (EBP-aligned) | **First-publication window (~2027-08)** | Extra pangenome haplotypes only; do not publish standalone genome-wide analyses or stage on public `v1_web` while reserved |
| All other reads (SRA / ENA) | INSDC open access | No restriction | Cite each source study and BioProject |

## JGI

JGI has two versions of its policy, split by when the proposal was accepted.
Both reserve genome-wide analyses to the principal investigator until the
data move to unreserved status, and both forbid redistributing the assembly
and reads before then. After that the data are free for any use.

### The v3.1 reference

- JGI proposal 877, accepted 2012-03-22, so the **pre-November-2018** policy
  applies, as updated on 2021-05-20.
- That update lifts use restrictions when the data are published, and by
  2023-05-31 at the latest. The assembly was published in 2021 (Ma et al.,
  F1000Research 10:289) and the deadline has passed.
- JGI's file list marks every file of genome 668 `Unrestricted`
  (read by `zostera fetch-reference --plan`).
- So genome-wide analyses of the kind this project plans (gene families,
  repeats, whole-genome comparison), which the policy would otherwise
  reserve, are open, and a copy of the bundle may be kept on gannet.
- The release's own `Zmarina_668_v3.1.DataReleasePolicy.html`, kept in the
  bundle and read on 2026-12-01, says the data set is public, asks that
  Ma et al. 2021 be cited, and names the principal collaborators (Olsen,
  Van de Peer, Schmutz). It adds no restriction.

### The resequencing panel

The 201 single-plant projects were sequenced under **JGI Community Sequencing
Program (CSP) 502951** (2016; PIs J. Eisen, J. J. Stachowicz, J. L. Olsen;
proposal DOI `10.46936/10.25585/60000773`) and their reads have been in SRA
since 2019. They were published in **Yu et al. 2023** (*Nature Plants*
9:1207–1220, doi:10.1038/s41477-023-01464-3). Restrictions ended on both
publication and the two-year release mark, so the panel is **unrestricted**.

### What JGI asks of any publication

1. Include this acknowledgment, as worded by JGI:

   > These sequence data were produced by the US Department of Energy Joint
   > Genome Institute https://www.jgi.doe.gov in collaboration with the user
   > community.

2. Cite the JGI resources used (Phytozome) and the source of the data: the
   genome papers (Olsen et al. 2016, Nature; Ma et al. 2021, F1000Research)
   and the JGI data DOI, 10.25585/1487798.
3. Notify JGI when the paper is published.

The policy's no-warranty notice is required only when redistributing data
that are still reserved, which is not our case. Bundles on gannet carry a
`DATA_USE.txt` naming the source and these terms anyway, because gannet's
`v1_web` is publicly served and anyone who finds a copy there should be sent
back to JGI.

### If JGI data that are still reserved come into scope

Any JGI dataset released less than two years ago and not yet published by its
PI is reserved. Before using one: contact the PI named on its portal page
about what we plan, do not put it on gannet's public web directory, and
record the agreement here. `zostera fetch-reference --plan` shows JGI's
status for each file; anything other than `Unrestricted` in JGI's list is the
signal.

## Figshare (California assemblies)

CC BY 4.0: use, modification and redistribution are allowed with attribution.
Cite Moore et al. 2025 (Nature Plants 11:2409, doi:10.1038/s41477-025-02142-2)
and the dataset DOIs: 10.6084/m9.figshare.28702679 (*Z. marina*), .28710650
(*Z. pacifica*), .28710710 (hybrid).

## Canadian BioGenome Project

NCBI BioProject `PRJNA1247564` (registered 2025-04-07) states that data are
released under the Canadian BioGenome Project (CBP) Open Data Release Policy.
CBP aligns with Earth BioGenome Project (EBP), Fort Lauderdale, and Sanger
data-sharing principles: rapid deposition to INSDC repositories is paired with
protection of data producers' right of **first genome-wide publication**,
typically up to **1 year from public release**.

Because the `laZosMari18` assemblies are dated 2026-08 and no genome paper has
been found yet, assume a first-publication reservation through **~2027-08**
unless a genome paper appears first:

- Use them only as extra haplotypes in the pangenome graph; do not publish
  standalone genome-wide descriptions or analyses of `laZosMari18`.
- Do **not** redistribute `laZosMari18` on `gannet`'s public `v1_web` directory
  while the reservation window may still be active.
- Re-check for a CBP publication before submitting any manuscript.

## Everything else

Reads deposited in SRA, ENA or DDBJ carry no use restriction. Scientific
courtesy still applies: cite the source study of every BioProject used (table
below), and see PLAN.md section 8 on contacting data generators.

## Source studies and citations

| Dataset / assembly | Citation / DOI | Notes |
|---|---|---|
| `Zmarina_668_v3.1`, `PRJNA701932`, `PRJNA41721` | Olsen et al. 2016 (*Nature* 530:331); Ma et al. 2021 (*F1000Research* 10:289, doi:10.12688/f1000research.38156.1) | JGI proposal 877, doi:10.25585/1487798 |
| JGI panel (201 BioProjects) | Yu et al. 2023 (*Nature Plants* 9:1207–1220, doi:10.1038/s41477-023-01464-3) | JGI CSP 502951, doi:10.46936/10.25585/60000773 |
| `PRJNA1237350` & California assemblies | Moore et al. 2025 (*Nature Plants* 11:2409, doi:10.1038/s41477-025-02142-2) | Figshare DOIs `.28702679`, `.28710650`, `.28710710` (CC BY 4.0) |
| `PRJNA887384` | Schiebelhut et al. 2023 (*Molecular Ecology*, doi:10.1111/mec.16899) | Bodega Harbor & Tomales Bay |
| `PRJNA891275` | Jeffery et al. 2024 (*Evolutionary Applications*, doi:10.1111/eva.13671) | **Pool-seq** (23 sites, 30–55 shoots/pool) |
| `PRJNA887464` | UC Davis Bodega Harbor common garden (Stachowicz/DuBois group) | Check publication status before submission |
| `PRJEB50028` | ECOGENOME project (Center for Coastal Research, Univ. of Agder; RCN 280453) | Check publication status before submission |
| `PRJNA557092` | Yu et al. 2020 (*Nature Ecology & Evolution*, doi:10.1038/s41559-020-1196-4) | Ängsö clone modules |
| `PRJNA575339` | Jueterbock et al. 2020 (*Frontiers in Plant Science* 11:571646, doi:10.3389/fpls.2020.571646) | Åland heat-stress methylome study |
| `PRJNA972892` | Khachaturyan et al. 2023 (*Genome Biology and Evolution*, doi:10.1093/gbe/evad167) | Ängsö clone ramets / organellar genomics |
| `PRJNA806459`, `PRJNA1025927`, `PRJNA1029757` | Yu et al. 2024 (*Nature Ecology & Evolution* 8:1327–1336, doi:10.1038/s41559-024-02439-z) | Bodega cultured clones, Baltic clonal lineages, Kiel seedlings |

## Where the terms are recorded

- `data/reference/genome_assemblies.yaml`: `licence` or `data_policy`, and
  `acknowledgment`, per assembly.
- Each bundle: `DATA_USE.txt` and the same fields in
  `reference_provenance.json`, written by `zostera fetch-reference`.
- `data/mirror_projects.yaml`: a note on the JGI panel.
