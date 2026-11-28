#!/usr/bin/env bash
# =============================================================================
# install_benchmark_tools.sh - conda environments for the benchmark.
#   bench    : Python 3.11 + matplotlib + Node.js (runs the scripts and Genome Synteny Studio CLI)
#   mummer3  : MUMmer 3.23 (nucmer, promer; MUMmer 4's promer is broken on bioconda)
#   pmauve   : progressiveMauve (bioconda "progressivemauve", static build)
#   mcscanx  : MCScanX + DIAMOND
#   datasets : NCBI datasets CLI (only for fetch_ncbi_genomes.sh)
# Existing environments with these names are left alone.
# Usage: bash install_benchmark_tools.sh
# =============================================================================
set -euo pipefail
have () { conda env list | awk '{print $1}' | grep -qx "$1"; }
mk () { local n="$1"; shift; if have "$n"; then echo "  $n: exists"; else echo "  creating $n"; conda create -y -q -n "$n" --override-channels -c conda-forge -c bioconda "$@"; fi; }
mk bench python=3.11 matplotlib nodejs=20
mk mummer3 mummer=3.23
mk pmauve progressivemauve       # statically linked build; the "mauve" package can fail with a boost symbol error
mk mcscanx mcscanx diamond
mk datasets ncbi-datasets-cli
echo
echo "Check:"
conda run -n bench node --version
conda run -n mummer3 promer -V 2>&1 | head -1
conda run -n pmauve progressiveMauve --version 2>&1 | head -1 || true
conda run -n mcscanx diamond version
echo "Done."
