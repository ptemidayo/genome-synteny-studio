#!/usr/bin/env bash
# Annotate the Bdellovibrionota genomes used in real_pairs_accessions.tsv with Bakta, one by one,
# writing bakta/<name>/<name>.gff3 (GFF3 with ##FASTA). Genomes already annotated are skipped.
# Usage: bash annotate_bdello.sh genomes_list.tsv [bakta_db]
#   genomes_list.tsv: name <TAB> FASTA path   (e.g. "kdesi  /path/kdesi_ref.fna")
set -euo pipefail
LIST="${1:?list of name<TAB>fasta}"; DB="${2:-$HOME/databases/bakta/db-light}"
while IFS=$'\t' read -r name fa; do
  [ -z "${name// }" ] && continue; case "$name" in \#*) continue;; esac
  if [ -s "bakta/$name/$name.gff3" ]; then echo "$name: done already"; continue; fi
  echo "$name: annotating $fa"
  conda run -n bakta bakta --db "$DB" --prefix "$name" --locus-tag "$name" --output "bakta/$name" \
      --threads 2 --force "$fa" > "bakta_$name.log" 2>&1
  grep -c $'\tCDS\t' "bakta/$name/$name.gff3" | sed "s/^/$name: CDS = /"
done < "$LIST"
