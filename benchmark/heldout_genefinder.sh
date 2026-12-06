#!/usr/bin/env bash
# =============================================================================
# heldout_genefinder.sh - test the built-in gene finder on genomes that were NOT used while it
# was developed (LBG2026, HD100 and S. oleivorans ASS1 were), against their NCBI annotation.
#
# Usage:  bash heldout_genefinder.sh OUTDIR [taxa.txt]
#
# taxa.txt: one species name per line; the NCBI reference genome of each is downloaded with its
# annotation. The default list spans 29-72 % G+C, with most genomes above 60 % G+C, where the
# version 1.1 predictor failed. Needs NCBI `datasets` and node.
# Output: OUTDIR/orf_accuracy_heldout.tsv (same columns as orf_accuracy.js) and
#         OUTDIR/heldout_accessions.tsv (which assembly was used for each species).
# =============================================================================
set -euo pipefail
OUT="${1:?output folder}"; TAXA="${2:-}"
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT/genomes"
if [ -z "$TAXA" ]; then
  TAXA="$OUT/taxa.txt"
  cat > "$TAXA" <<'EOF'
Streptomyces coelicolor
Deinococcus radiodurans
Burkholderia pseudomallei
Mycobacterium tuberculosis
Rhodobacter sphaeroides
Caulobacter vibrioides
Campylobacter jejuni
Clostridioides difficile
EOF
fi
ARGS=(); : > "$OUT/heldout_accessions.tsv"
while IFS= read -r sp; do
  [ -z "${sp// }" ] && continue
  d="$OUT/genomes/${sp// /_}"
  if [ ! -s "$d/genome.fna" ]; then
    rm -rf "$d"; mkdir -p "$d"
    datasets download genome taxon "$sp" --reference --assembly-level complete --include genome,gff3 --filename "$d/x.zip" >&2 || { echo "skip $sp (no reference genome)" >&2; rm -rf "$d"; continue; }
    unzip -q -o "$d/x.zip" -d "$d"
    acc=$(ls "$d/ncbi_dataset/data" | grep -E '^GC[AF]_' | head -1)
    cat "$d/ncbi_dataset/data/$acc"/*_genomic.fna > "$d/genome.fna"
    cp "$d/ncbi_dataset/data/$acc/genomic.gff" "$d/genome.gff3"
    echo -e "$sp\t$acc" >> "$OUT/heldout_accessions.tsv"
  fi
  ARGS+=(--genome "$d/genome.fna" "$d/genome.gff3" --name "${sp// /_}")
done < "$TAXA"
node "$HERE/orf_accuracy.js" --out "$OUT/orf_accuracy_heldout.tsv" "${ARGS[@]}"
echo; column -t -s $'\t' "$OUT/orf_accuracy_heldout.tsv"; echo; cat "$OUT/heldout_accessions.tsv"
