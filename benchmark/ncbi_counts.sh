#!/usr/bin/env bash
# ncbi_counts.sh - numbers of bacterial genome assemblies at NCBI by assembly level, with the date,
# for the Introduction. Needs NCBI `datasets`.  Usage: bash ncbi_counts.sh
set -euo pipefail
echo "NCBI bacterial genome assemblies (taxon 2), counted $(date +%Y-%m-%d)"
printf "%-12s %12s %12s\n" level GenBank_all RefSeq
for lvl in complete chromosome scaffold contig; do
  all=$(datasets summary genome taxon 2 --assembly-level "$lvl" --limit 1 | python3 -c "import json,sys;print(json.load(sys.stdin).get('total_count',0))")
  ref=$(datasets summary genome taxon 2 --assembly-level "$lvl" --assembly-source RefSeq --limit 1 | python3 -c "import json,sys;print(json.load(sys.stdin).get('total_count',0))")
  printf "%-12s %12s %12s\n" "$lvl" "$all" "$ref"
done
echo "Complete = 'complete'. Drafts = 'scaffold' + 'contig' ('chromosome' assemblies may still contain gaps)."
