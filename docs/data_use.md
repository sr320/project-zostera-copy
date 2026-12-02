# Data use terms and acknowledgments

Every dataset this project uses is public, but not all on the same terms.
This page records which terms apply to what, what they oblige us to do, and
what has to appear in any publication. Checked 2026-12-01; recheck before
submitting anything.

## Summary

| Data | Terms | Status for us | What we owe |
|---|---|---|---|
| *Z. marina* v3.1 reference (JGI Phytozome genome 668) | JGI Data Usage Policy, proposals accepted before November 2018 | **Unrestricted** | JGI acknowledgment; cite Phytozome and the genome papers; tell JGI on publication |
| JGI range-wide resequencing panel (201 BioProjects, PRJNA4562xx–PRJNA4632xx) | JGI Data Usage Policy | Unreserved (see below; proposal to confirm) | JGI acknowledgment; cite the source paper |
| California assemblies (Figshare) | CC BY 4.0 | Free to use and redistribute with attribution | Cite Moore et al. 2025 and the Figshare DOIs |
| Canadian haplotype pair (laZosMari18) and its reads | Canadian BioGenome Project Open Data Release Policy | **Not read yet** | Read the policy before any genome-wide analysis of these assemblies is published |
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

The 201 single-plant projects were sequenced at JGI and their reads have been
in SRA since 2019. Whichever version of the policy applies, restrictions end
on publication of the dataset or two years after public release, and both
have happened. Still to confirm in phase 0: the JGI proposal these belong to,
and the source paper to cite (believed to be the range-wide colonisation
study in Nature Plants, 2023).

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

The BioProject record for the eelgrass reads says the data are released under
the Canadian BioGenome Project Open Data Release Policy. Genome-project
policies of this kind usually reserve the first genome-wide analysis to the
project for a period. The assemblies are dated 2026-08 and no genome paper was
found, so assume a reservation may be in force until the policy has been read.
The plan uses these assemblies only as extra haplotypes in the pangenome, not
as a result in themselves.

## Everything else

Reads deposited in SRA, ENA or DDBJ carry no use restriction. Scientific
courtesy still applies: cite the source study of every BioProject used
(to be compiled in `metadata/samples.tsv` and the reference list, phase 0),
and see PLAN.md section 8 on contacting data generators.

## Where the terms are recorded

- `data/reference/genome_assemblies.yaml`: `licence` or `data_policy`, and
  `acknowledgment`, per assembly.
- Each bundle: `DATA_USE.txt` and the same fields in
  `reference_provenance.json`, written by `zostera fetch-reference`.
- `data/mirror_projects.yaml`: a note on the JGI panel.
