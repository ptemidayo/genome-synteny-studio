#!/usr/bin/env bash
# =============================================================================
# fetch_ncbi_genomes.sh - download genomes (FASTA + GFF3) from NCBI and write the pair list
# used by real_genome_agreement.py.
#
# Input: a tab-separated file, one genome pair per line, no header:
#   set_id  reference_accession  query_accession
# e.g.
#   bdello_Bd5_SSB    GCF_xxxxxxxxx.x   GCF_yyyyyyyyy.y
# (choose real accessions; NCBI Datasets: https://www.ncbi.nlm.nih.gov/datasets/genome/)
#
# Usage:  bash fetch_ncbi_genomes.sh pairs_accessions.tsv genomes/ > pairs.tsv
# Needs the NCBI `datasets` command line tool (conda install -c conda-forge ncbi-datasets-cli).
# Genomes without an NCBI annotation are flagged; annotate them (e.g. with Bakta) and edit the
# pair list to point at that GFF3.
# =============================================================================
set -euo pipefail
LIST="${1:?pair list}"; OUT="${2:?output folder}"
mkdir -p "$OUT"
fetch () {
  local acc="$1" d="$OUT/$1"
  if [ ! -s "$d/genome.fna" ]; then
    rm -rf "$d.tmp"; mkdir -p "$d.tmp"
    datasets download genome accession "$acc" --include genome,gff3 --filename "$d.tmp/x.zip" >&2
    unzip -q -o "$d.tmp/x.zip" -d "$d.tmp"
    mkdir -p "$d"
    cat "$d.tmp"/ncbi_dataset/data/"$acc"/*_genomic.fna > "$d/genome.fna"
    if [ -s "$d.tmp/ncbi_dataset/data/$acc/genomic.gff" ]; then cp "$d.tmp/ncbi_dataset/data/$acc/genomic.gff" "$d/genome.gff3"; fi
    rm -rf "$d.tmp"
  fi
  if [ ! -s "$d/genome.gff3" ] || ! grep -q $'\tCDS\t' "$d/genome.gff3"; then
    echo "WARNING: $acc has no NCBI gene annotation; annotate it (e.g. Bakta) and update $d/genome.gff3" >&2
  fi
  local name
  name=$(datasets summary genome accession "$acc" --as-json-lines 2>/dev/null | python3 -c \
    'import json,sys; d=json.loads(sys.stdin.readline()); o=d.get("organism",{}); s=o.get("infraspecific_names",{}).get("strain",""); n=o.get("organism_name",""); print((n+" "+s).strip() if s and s not in n else n)' 2>/dev/null || true)
  echo "${name:-$acc}"
}
printf "set_id\tref_label\tref_fasta\tref_gff\tquery_label\tquery_fasta\tquery_gff\n"
while IFS=$'\t' read -r sid r q; do
  [ -z "${sid// }" ] && continue; case "$sid" in \#*) continue;; esac
  rn=$(fetch "$r"); qn=$(fetch "$q")
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$sid" "$rn" "$OUT/$r/genome.fna" "$OUT/$r/genome.gff3" "$qn" "$OUT/$q/genome.fna" "$OUT/$q/genome.gff3"
done < "$LIST"
