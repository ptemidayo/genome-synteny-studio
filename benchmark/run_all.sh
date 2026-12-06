#!/usr/bin/env bash
# =============================================================================
# run_all.sh - the complete simulated benchmark in one command.
#
# Usage:  bash run_all.sh bases.tsv OUTDIR [quick|full]
#
# bases.tsv: tab-separated, no header, one complete annotated chromosome per line:
#   name    genome.fna    genome.gff3
# (a Bakta GFF3 with its ##FASTA section can be given as both files)
#
#   quick : divergence 0,20,40 %, 1 replicate per base, 5 orientation trials   (~10-30 min per base)
#   full  : divergence 0,10,20,30,40,50 %, 5 replicates, 50 orientation trials (several hours)
#
# Steps: simulate -> run and score all tools -> figures -> orientation test ->
#        gene-prediction accuracy -> run-time scaling.
# Environment names can be changed with ENV_BENCH, ENV_MUMMER, ENV_MAUVE, ENV_MCSCANX;
# RUNNER sets how environments are called (default "conda run --no-capture-output -n {env}").
# SEED sets the random seed of the simulations (default 1); use a new seed for a held-out test set.
# =============================================================================
set -euo pipefail
BASES="${1:?bases.tsv}"; OUT="${2:?output folder}"; MODE="${3:-quick}"
HERE=$(cd "$(dirname "$0")" && pwd)
ENV_BENCH="${ENV_BENCH:-bench}"; ENV_MUMMER="${ENV_MUMMER:-mummer3}"; ENV_MAUVE="${ENV_MAUVE:-pmauve}"; ENV_MCSCANX="${ENV_MCSCANX:-mcscanx}"
DEFAULT_RUNNER='conda run --no-capture-output -n {env}'
RUNNER="${RUNNER:-$DEFAULT_RUNNER}"
TOOLS="${TOOLS:-gss,gss_fasta,nucmer,promer,mauve,mcscanx}"
SEED="${SEED:-1}"
PAT="{env}"
B () { ${RUNNER//$PAT/$ENV_BENCH} "$@"; }
if [ "$MODE" = full ]; then DIV=0,10,20,30,40,50; REPS=5; TRIALS=50; else DIV=0,20,40; REPS=1; TRIALS=5; fi
mkdir -p "$OUT"
echo ">> [1/6] Simulating genomes ($MODE: divergence $DIV %, $REPS replicate(s))"
GEN_ARGS=()
while IFS=$'\t' read -r name fa gff; do
  [ -z "${name// }" ] && continue; case "$name" in \#*) continue;; esac
  B python3 "$HERE/simulate_genomes.py" --fasta "$fa" --gff "$gff" --name "$name" --out "$OUT/sim" --aa-div "$DIV" --reps "$REPS" --seed "$SEED" < /dev/null
  GEN_ARGS+=(--genome "$fa" "$gff" --name "$name")
done < "$BASES"
echo ">> [2/6] Running and scoring tools: $TOOLS"
B python3 "$HERE/run_benchmark.py" --sim "$OUT/sim" --out "$OUT/results" --tools "$TOOLS" --runner "$RUNNER" \
  --env-mummer "$ENV_MUMMER" --env-mauve "$ENV_MAUVE" --env-mcscanx "$ENV_MCSCANX" --node node
echo ">> [3/6] Figures"
B python3 "$HERE/plot_benchmark.py" --scores "$OUT/results/scores.tsv" --out "$OUT/figures"
echo ">> [4/6] Orientation test ($TRIALS trials per genome)"
B node "$HERE/orientation_test.js" --out "$OUT/orientation.tsv" --trials "$TRIALS" "${GEN_ARGS[@]}"
echo ">> [5/6] Gene-prediction accuracy (FASTA-only mode)"
B node "$HERE/orf_accuracy.js" --out "$OUT/orf_accuracy.tsv" "${GEN_ARGS[@]}"
echo ">> [6/6] Run-time scaling, 2-5 genomes"
B python3 "$HERE/runtime_scaling.py" --sim "$OUT/sim" --out "$OUT/runtime_scaling.tsv" --repeats 3 --level 20
echo
echo "Done. Main outputs:"
echo "  $OUT/figures/benchmark_accuracy.png   (Figure: accuracy vs divergence)"
echo "  $OUT/figures/summary_table.tsv        (Table: mean +/- SD per tool and divergence)"
echo "  $OUT/results/scores.tsv                (every run)"
echo "  $OUT/orientation.tsv, orientation.origin.tsv, orf_accuracy.tsv, runtime_scaling.tsv"
