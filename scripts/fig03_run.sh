#!/usr/bin/env bash
# Full run of the Figure 3 simulation, after scripts/fig03_simbu_prepare.R:
#   setsid nohup bash scripts/fig03_run.sh > logs/fig03_run_$(date +%F).log 2>&1 < /dev/null &
# A stored fit is not run again, so the script can be restarted.
set -uo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_CORETYPE=Haswell OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cores=${CORES:-45}
R="Rscript --no-save --no-restore scripts/fig03_simbu_pseudobulk.R"
$R stages=data,decovart cores="$cores"
$R stages=comparators cores="$cores" \
  methods=NNLS,RLM,lsei,WLS,GLS,DWLS,DeMixSC,SCDC,CIBERSORT,DICEPro,ReDeconv,DECALS,RNA-Sieve,MuSiC,MEAD
$R stages=comparators cores="$cores" methods="Diagonal likelihood"
$R stages=comparators cores="$((2 * cores))" methods=BayesPrism
$R stages=intervals cores="$cores"
$R stages=tables
