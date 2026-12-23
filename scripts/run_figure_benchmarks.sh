#!/usr/bin/env bash
# Run figure benchmarks at the same time, as independent R processes with
# their own logs. Each script uses a third of half the cores (CORES at its
# top), so three together stay within half the machine.
#
#   nohup bash scripts/run_figure_benchmarks.sh \
#     > "logs/figures_$(date +%F).log" 2>&1 &
#   # a subset: bash scripts/run_figure_benchmarks.sh B3_bivariate_population fig02_bivariate_single_cell
#
# OpenBLAS 0.3.20 (Ubuntu 22.04) selects a faulty kernel on the Intel Xeon
# w9-3575X; the variables below must be set before R starts.
set -u
cd "$(dirname "$0")/.."
export OPENBLAS_CORETYPE=Haswell
export OPENBLAS_NUM_THREADS=1
mkdir -p logs
day=$(date +%F)

declare -A scripts=(
  [B3_bivariate_population]=B3_bivariate_population
  [fig02_bivariate_single_cell]=fig02_bivariate_single_cell
  [C_advanced_simulation]=C_advanced_simulation
)
declare -A labels=(
  [B3_bivariate_population]=B3_bivariate_population
  [fig02_bivariate_single_cell]=fig02_bivariate_single_cell
  [C_advanced_simulation]=C_advanced_simulation
)

run() {
  local figure=$1
  local script="${scripts[$figure]}.R"
  local status=0
  echo "$(date '+%F %T') start ${script}"
  Rscript --no-save --no-restore "scripts/${script}" \
    > "logs/${figure}_${day}_${labels[$figure]}.log" 2>&1 || status=$?
  echo "$(date '+%F %T') end ${script} (exit ${status})"
}

figures=("$@")
if [ ${#figures[@]} -eq 0 ]; then
  figures=(fig02_bivariate_single_cell B3_bivariate_population)
fi
for figure in "${figures[@]}"; do
  if [ -z "${scripts[$figure]+x}" ]; then
    echo "Unknown figure ${figure}; expected fig02_bivariate_single_cell, B3_bivariate_population or C_advanced_simulation." >&2
    exit 2
  fi
done
for figure in "${figures[@]}"; do
  run "$figure" &
done
wait
