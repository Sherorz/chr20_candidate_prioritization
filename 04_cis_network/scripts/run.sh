#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
if [[ -z "${STAT_PY:-}" ]]; then
  STAT_PY="python3"
  if [[ -x "$HOME/miniconda3/envs/singlecell/bin/python" ]]; then STAT_PY="$HOME/miniconda3/envs/singlecell/bin/python"; fi
fi
export MPLCONFIGDIR="$(mktemp -d)" PYTHONDONTWRITEBYTECODE=1
export XDG_CACHE_HOME="$MPLCONFIGDIR" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
trap 'rm -rf "$MPLCONFIGDIR"' EXIT
mkdir -p audit figures/source_data networks network_by_organ
case "${1:-project}" in
  project) "$STAT_PY" scripts/01_prepare.py ;;
  portable) test -f audit/M1_tests.tsv.gz && test -f audit/M2_tests.tsv.gz ;;
  *) echo 'Use: bash scripts/run.sh [project|portable]' >&2; exit 2;;
esac
for f in 02_network 03_compare 04_statistics_figures 05_network_figures 06_verify 07_report 08_html; do
  "$STAT_PY" scripts/"$f".py
done
