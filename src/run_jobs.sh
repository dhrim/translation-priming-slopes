#!/usr/bin/env bash
# Usage: bash run_jobs.sh <jobs.txt> [parallel]
set -uo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
export REPO
JOBS=$(realpath "$1"); P=${2:-64}
SIM=$REPO/src/simulate.py; SUMR=$REPO/src/summarize.R; SUMP=$REPO/src/summarize_study.R
EX=$REPO/multilink/release/simulations/example
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 R_NUM_THREADS=1
try_one() { local typ=$1 out=$2; shift 2
  if [ ! -f $out/meta.json ]; then
    rm -f $out/trials.csv
    python $SIM --ex $EX --out $out "$@" > $out/sim.log 2>&1 || return 1
  fi
  if [ $typ = cal ]; then Rscript $SUMR $out > $out/sum.log 2>&1 || return 1; [ -f $out/summary.json ]
  else Rscript $SUMP $out > $out/sum.log 2>&1 || return 1; [ -f $out/feat.json ]; fi; }
run_one() { local typ=$1 out=$2
  [ $typ = cal ] && [ -f $out/summary.json ] && return 0
  [ $typ = sim ] && [ -f $out/feat.json ] && return 0
  mkdir -p $out
  try_one "$@" && { rm -f $out/trials.csv.gz; [ $typ = sim ] && gzip -f $out/trials.csv; return 0; }
  rm -f $out/meta.json $out/trials.csv $out/summary.json $out/feat.json
  try_one "$@" && { [ $typ = sim ] && gzip -f $out/trials.csv; return 0; }
  touch $out/FAILED; echo "FAIL $out" >> ${JOBS%.txt}.fail.txt; }
export -f try_one run_one; export JOBS EX SIM SUMR SUMP
grep . "$JOBS" | xargs -r -P $P -L 1 bash -c 'run_one "$@"' _
echo "ALL_DONE fails: $( [ -f ${JOBS%.txt}.fail.txt ] && grep -c '^FAIL' ${JOBS%.txt}.fail.txt || echo 0 )"
