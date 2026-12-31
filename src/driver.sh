#!/usr/bin/env bash
# Usage: bash driver.sh <parallel> <repetition...>
set -uo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
PAR=$1; shift
mkdir -p $REPO/work/calibration/runs; J=$REPO/work/calibration/jobs.txt
while true; do
  python $REPO/src/calibration.py step $J "$@" || exit 1
  [ -s $J ] || break
  rm -f ${J%.txt}.fail.txt
  bash $REPO/src/run_jobs.sh $J $PAR
done
