#!/usr/bin/env bash
# Copy the reference bundle (genome, bwa-mem2 index, masks, windows) from
# gannet to klone over HTTPS, then check every file the provenance lists
# against its SHA-256 (docs/workflows.md, On klone). Reading gannet needs no
# key. Run it as a job, not on a login node:
#
#   sbatch bin/klone-fetch-reference.sh
#
# Files already there are skipped (wget -N), so it can be re-run after a
# failure or a reference update.
#
#SBATCH --job-name=zostera-fetch-ref
#SBATCH --account=coenv
#SBATCH --partition=compute
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=6:00:00
#SBATCH --output=zostera-fetch-ref-%j.log
set -euo pipefail

assembly=${1:-Zmarina_668_v3.1}
url=${ZOSTERA_GANNET_URL:-https://gannet.fish.washington.edu/v1_web/project-zostera-copy}/reference/$assembly/
dest=${ZOSTERA_REFERENCE:-/gscratch/srlab/$USER/zostera/reference}/$assembly
mkdir -p "$dest"
cd "$dest"

# -r -np: the bundle's tree only; -nH --cut-dirs: lay it out under $dest;
# -R: not the directory listings themselves.
cut=$(echo "$url" | sed -E 's#https?://[^/]+/##; s#/$##' | awk -F/ '{print NF}')
wget -q -r -np -nH --cut-dirs="$cut" -N -e robots=off -R 'index.html*' "$url"
echo "fetched $(find . -type f | wc -l) files, $(du -sh . | cut -f1), into $dest"

# Every file reference_provenance.json lists, against its SHA-256; then the
# bwa-mem2 index against the FASTA it was built from.
python3 - <<'EOF'
import hashlib, json, sys
from pathlib import Path

prov = json.loads(Path("reference_provenance.json").read_text())
bad = []
for f in prov.get("files", []):
    p = Path(f["file"])
    if not p.exists():
        bad.append(f"{f['file']}: missing")
        continue
    if not f.get("sha256"):
        continue
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    if h.hexdigest() != f["sha256"]:
        bad.append(f"{f['file']}: SHA-256 differs")
fasta = prov.get("alignment_fasta", "genomic.fna")
want = next((f["sha256"] for f in prov.get("files", []) if f["file"] == fasta), None)
idx = Path("bwamem2/genome.sha256")
if not idx.exists():
    bad.append("bwamem2/genome.sha256: missing (index not built on raven?)")
elif want and idx.read_text().strip() != want:
    bad.append(f"bwamem2 index was built from a different {fasta}")
for b in bad:
    print("problem:", b, file=sys.stderr)
sys.exit(1 if bad else 0)
EOF
echo "ok: $dest matches its provenance"
