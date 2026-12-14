#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export ERV03_CACHE="$(mktemp -d)"
trap 'rm -rf "$ERV03_CACHE"' EXIT
export MPLCONFIGDIR="$ERV03_CACHE/mpl"
export XDG_CACHE_HOME="$ERV03_CACHE/cache"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
STAT_PY="${STAT_PY:-$HOME/miniconda3/envs/singlecell/bin/python}"
mkdir -p figures/source_data audit
Rscript scripts/00_expression.R
"$STAT_PY" scripts/01_catalog.py
"$STAT_PY" scripts/02_models.py
"$STAT_PY" scripts/03_rank_report.py
"$STAT_PY" scripts/04_figures.py
"$STAT_PY" scripts/05_verify.py

"$STAT_PY" scripts/06_report.py
