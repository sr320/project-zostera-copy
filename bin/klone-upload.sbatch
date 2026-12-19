#!/usr/bin/env bash
# Copy a klone batch's results to gannet (docs/workflows.md, "Results to gannet, then clear").
#
#   sbatch bin/klone-upload.sbatch
#
# Submit from the repo checkout on a klone login node, after `zostera qc` and
# `zostera copynumber`. Runs on a compute node: gannet refuses SSH from klone's
# login nodes. Steps:
#   1. keep this batch's own QC table as $base/alignment_qc.<ASM>.tsv.batch-only.<job>;
#   2. `zostera merge-gannet`: add gannet's plants to the QC table and to the
#      copy number cohort files of every study in the batch (HTTPS reads only);
#   3. `zostera cn-correct`: the noise-scaled gene copy number correction, for
#      studies in the batch listed in data/cn_correction.yaml (HTTPS reads only);
#   4. rsync to gannet (never --delete);
#   5. a dry-run rsync, which must list nothing left to copy.
#
#SBATCH --job-name=zostera-upload
#SBATCH --account=coenv
#SBATCH --partition=compute
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=8:00:00
#SBATCH --output=zostera-upload-%j.log
set -euo pipefail

base=/gscratch/srlab/$USER/zostera
results=${ZOSTERA_RESULTS:-$base/results}
dest=${ZOSTERA_UPLOAD_DEST:-gannet:/volume1/v1_web/project-zostera-copy}
dirs=(alignments depth runs qc copynumber)
export ZOSTERA_REPO=${ZOSTERA_REPO:-$PWD}  # the checkout this job was submitted from

source /gscratch/srlab/$USER/miniforge3/etc/profile.d/conda.sh
conda activate zostera
command -v zostera >/dev/null || { echo "zostera is not on PATH (conda env zostera)" >&2; exit 1; }
cd "$results"
for d in "${dirs[@]}"; do [ -d "$d" ] || { echo "no $results/$d: run the batch, zostera qc and zostera copynumber first" >&2; exit 1; }; done

echo "upload job ${SLURM_JOB_ID:-(not under Slurm)} on $(hostname), $(date -Is)"
for f in qc/alignment_qc.*.tsv; do cp "$f" "$base/${f##*/}.batch-only.${SLURM_JOB_ID:-local}"; done
zostera merge-gannet --results "$results"
zostera cn-correct --results "$results"

start=$(date +%s)
rsync -a --partial --timeout=600 "${dirs[@]}" "$dest/"
echo "uploaded in $(( ($(date +%s) - start) / 60 )) min"

left=$(rsync -an --itemize-changes "${dirs[@]}" "$dest/" | wc -l)
if [ "$left" -ne 0 ]; then
  echo "UPLOAD INCOMPLETE: $left item(s) differ between klone and gannet" >&2
  exit 1
fi
echo "GANNET MATCHES KLONE"
