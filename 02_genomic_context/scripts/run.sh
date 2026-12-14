#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="${MPLCONFIGDIR:-${TMPDIR:-/tmp}/erv-context-mpl}"
BIO_PY="${BIO_PY:-$HOME/miniconda3/envs/data_analysis/bin/python}"
STAT_PY="${STAT_PY:-$HOME/miniconda3/envs/singlecell/bin/python}"
mkdir -p audit figures/source_data
python3 scripts/00_quant_reference.py
"$BIO_PY" scripts/01_structure.py
python3 scripts/02_annotation.py
"$STAT_PY" scripts/03_statistics.py
"$STAT_PY" scripts/04_figures.py
python3 scripts/05_verify.py
python3 scripts/06_report.py
