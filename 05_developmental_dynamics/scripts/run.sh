#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
if [[ -z "${STAT_PY:-}" ]]; then
 STAT_PY=python3
 if [[ -x "$HOME/miniconda3/envs/singlecell/bin/python" ]]; then STAT_PY="$HOME/miniconda3/envs/singlecell/bin/python"; fi
fi
export MPLCONFIGDIR="$(mktemp -d)" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export XDG_CACHE_HOME="$MPLCONFIGDIR"
trap 'rm -rf "$MPLCONFIGDIR"' EXIT
mkdir -p audit figures source_data
case "${1:-project}" in
 project)
 Rscript scripts/01_dynamics.R >audit/v_run.log 2>&1
 Rscript scripts/02_secondary.R >audit/a_run.log 2>&1
 "$STAT_PY" scripts/03_integrate.py >audit/integration.log 2>&1
 Rscript scripts/04_leave_age.R >audit/loo.log 2>&1
 Rscript scripts/04b_kidney.R
 "$STAT_PY" scripts/05_review.py
 ;;
 figures) ;;
 *) echo "Usage: bash scripts/run.sh [project|figures]" >&2; exit 2 ;;
esac
"$STAT_PY" scripts/06_figures.py >audit/plots.log 2>&1
if [[ "${1:-project}" == project ]]; then "$STAT_PY" scripts/07_audit.py >audit/verification.log 2>&1; fi
"$STAT_PY" scripts/08_publish.py
