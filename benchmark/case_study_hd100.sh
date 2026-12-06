#!/usr/bin/env bash
# =============================================================================
# case_study_hd100.sh - the Bdellovibrio case study with the type strain HD100 as reference.
#
# Usage:  bash case_study_hd100.sh genomes.tsv OUTDIR
#
# genomes.tsv: tab-separated, no header, HD100 FIRST (it becomes the reference), up to 5 lines:
#   label   genome.fna   genome.gff3        (the GFF3 column may be "-" for FASTA-only input)
# e.g.
#   HD100      hd100/genome.fna      hd100/bakta.gff3
#   Bd5        bd5/genome.fna        bd5/bakta.gff3
#   kdesi      kdesi/genome.fna      kdesi/bakta.gff3
#   SSB218315  ssb/genome.fna        ssb/bakta.gff3
#   R0         r0/genome.fna         r0/bakta.gff3
#
# Writes:
#   OUTDIR/oriented/      gss_cli run with orientation (as in the web page): blocks, partners, summary
#   OUTDIR/as_deposited/  the same run with --no-rotate: coordinates of the deposited sequences
#   OUTDIR/dnaA_table.tsv dnaA position and strand of every deposit + the orientation log
#   OUTDIR/table4_hd100.tsv  per-genome synteny with HD100 (the new Table 4)
# FASTA_ONLY=1 runs the comparison from FASTA alone (predicted genes, as in the paper's case study)
# while still using the GFF3 for the dnaA table. Give "-" as GFF3 when there is no annotation.
# =============================================================================
set -euo pipefail
LIST="${1:?genomes.tsv}"; OUT="${2:?output folder}"
HERE=$(cd "$(dirname "$0")" && pwd); CLI="$HERE/../cli/gss_cli.js"
mkdir -p "$OUT"
GARGS=(); DARGS=()
while IFS=$'\t' read -r label fa gff; do
  [ -z "${label// }" ] && continue; case "$label" in \#*) continue;; esac
  if [ "$gff" = "-" ] || [ -z "$gff" ]; then GARGS+=(--genome "$label" "$fa")
  else
    DARGS+=(--genome "$label" "$fa" "$gff")
    if [ "${FASTA_ONLY:-0}" = 1 ]; then GARGS+=(--genome "$label" "$fa"); else GARGS+=(--genome "$label" "$fa" "$gff"); fi
  fi
done < "$LIST"
echo ">> oriented run (reference = first genome)"
node "$CLI" --out "$OUT/oriented" --ref 1 "${GARGS[@]}"
echo ">> as-deposited run (--no-rotate)"
node "$CLI" --out "$OUT/as_deposited" --ref 1 --no-rotate "${GARGS[@]}"
if [ ${#DARGS[@]} -gt 0 ]; then
  python3 "$HERE/dnaA_table.py" "${DARGS[@]}" --summary "$OUT/oriented/summary.json" > "$OUT/dnaA_table.tsv"
else
  python3 - "$OUT/oriented/summary.json" > "$OUT/dnaA_table.tsv" <<'EOF'
import json, sys
print("# no annotation given: orientation log only")
for l in json.load(open(sys.argv[1])).get("rotLog", []): print("# " + l)
EOF
fi
python3 - "$OUT/oriented/blocks.tsv" "$OUT/oriented/summary.json" > "$OUT/table4_hd100.tsv" <<'EOF'
import csv, json, sys, collections
blocks = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
summ = json.load(open(sys.argv[2]))
by = collections.defaultdict(list)
for b in blocks: by[b["query_genome"]].append(b)
ref = summ.get("reference")
print("genome\tcollinear_blocks\tinverted_blocks\tinverted_kb_of_ref\tref_bp_in_blocks\tmean_aa_identity_weighted")
for g, bl in by.items():
    inv = [b for b in bl if b["strand"] == "-"]
    span = sum(int(b["ref_end"]) - int(b["ref_start"]) + 1 for b in bl)
    invkb = sum(int(b["ref_end"]) - int(b["ref_start"]) + 1 for b in inv) / 1000
    npair = sum(int(b["gene_pairs"]) for b in bl)
    ident = sum(float(b["mean_aa_identity"]) * int(b["gene_pairs"]) for b in bl) / max(npair, 1)
    print(f"{g}\t{len(bl)}\t{len(inv)}\t{invkb:.1f}\t{span}\t{ident:.1f}")
print(f"# reference: {ref}; ref_bp_in_blocks can count overlapping blocks twice; per-genome coverage and gene counts are in summary.json")
EOF
echo; cat "$OUT/dnaA_table.tsv"; echo; cat "$OUT/table4_hd100.tsv"
