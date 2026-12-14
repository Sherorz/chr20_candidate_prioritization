#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
python3 scripts/01_intervals.py
Rscript scripts/02_statistics.R
Rscript scripts/03_sensitivity.R
Rscript scripts/04_figures.R
python3 scripts/05_report.py
