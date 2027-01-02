#!/usr/bin/env bash
# Nextflow head job for one workflow run on UW Hyak klone (docs/workflows.md, On klone).
#
#   sbatch bin/klone-head.sbatch align --samplesheet samplesheets/klone-batch1.tsv
#   sbatch bin/klone-head.sbatch align --samplesheet samplesheets/klone-batch1.tsv -resume
#   sbatch bin/klone-head.sbatch call --samplesheet samplesheets/call-batch1.tsv
#   sbatch bin/klone-head.sbatch truthset --samplesheet samplesheets/truthset.tsv
#
# Submit from the repo checkout (/gscratch/srlab/$USER/github/project-zostera-copy)
# on a klone login node. The first argument is
# the workflow (align, call, reference or truthset); the rest go to `nextflow run`. Tasks go
# to ckpt-all through the klone profile; this job only drives them, so it
# runs on a non-preemptible partition (a preempted head job stops the run).
# The partition order is white-whale's: coenv compute first; when it is full,
# override on the command line, e.g.
#
#   sbatch -A srlab -p cpu-g2-mem2x bin/klone-head.sbatch align ...
#   sbatch -A coenv -p cpu-g2 bin/klone-head.sbatch align ...
#
#SBATCH --job-name=zostera-head
#SBATCH --account=coenv
#SBATCH --partition=compute
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=4-00:00:00
#SBATCH --output=zostera-head-%j.log
set -euo pipefail

workflow=${1:?usage: sbatch bin/klone-head.sbatch <align|call|reference|truthset> [nextflow args]}
shift
case $workflow in
  align|call|reference|truthset) ;;
  *) echo "unknown workflow: $workflow (align, call, reference or truthset)" >&2; exit 2 ;;
esac

# Everything on the lab fileset, never /gscratch/scrubbed: its shared quota
# fills and kills runs (2026-11-25). Do not export TMPDIR: Slurm forwards it
# to every task and into the containers; NXF_TEMP is Nextflow's own.
base=/gscratch/srlab/$USER/zostera
export NXF_HOME=${NXF_HOME:-$base/nxf-home}
export NXF_TEMP=${NXF_TEMP:-$base/tmp}
export NXF_ANSI_LOG=false
export ZOSTERA_WORKDIR=${ZOSTERA_WORKDIR:-$base/work}
export ZOSTERA_REFERENCE=${ZOSTERA_REFERENCE:-$base/reference}
export ZOSTERA_RESULTS=${ZOSTERA_RESULTS:-$base/results}
export ZOSTERA_APPTAINER_CACHEDIR=${ZOSTERA_APPTAINER_CACHEDIR:-$base/apptainer-cache}
mkdir -p "$NXF_HOME" "$NXF_TEMP" "$ZOSTERA_WORKDIR" "$ZOSTERA_RESULTS"

command -v nextflow >/dev/null || { echo "nextflow is not on PATH (see docs/workflows.md, On klone)" >&2; exit 1; }
[ -f "$ZOSTERA_REFERENCE/Zmarina_668_v3.1/reference_provenance.json" ] || {
  echo "no reference bundle under $ZOSTERA_REFERENCE; run bin/klone-fetch-reference.sh first" >&2; exit 1; }
if [ "$workflow" = "align" ]; then
  [ -d "$ZOSTERA_REFERENCE/Zmarina_668_v3.1/bwamem2" ] || {
    echo "no bwa-mem2 index under $ZOSTERA_REFERENCE/Zmarina_668_v3.1; run workflows/reference first" >&2; exit 1; }
elif [ "$workflow" = "call" ] || [ "$workflow" = "truthset" ]; then
  [ -f "$ZOSTERA_REFERENCE/Zmarina_668_v3.1/genomic.fna.fai" ] || {
    echo "no FASTA index under $ZOSTERA_REFERENCE/Zmarina_668_v3.1; run workflows/reference first" >&2; exit 1; }
fi

echo "head job ${SLURM_JOB_ID:-(not under Slurm)} on $(hostname), $(date -Is)"
echo "work $ZOSTERA_WORKDIR, results $ZOSTERA_RESULTS"
command -v hyakstorage >/dev/null && hyakstorage /gscratch/srlab || true

nextflow run "workflows/$workflow" -profile klone "$@"
