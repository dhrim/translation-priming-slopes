#!/usr/bin/env bash
# Usage: bash run_floor.sh <parallel>
set -uo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
C=$REPO/work/checks/floor; mkdir -p $C
python $REPO/src/floor_sens.py jobs || exit 1
for f in 0.3 0.5; do
  bash $REPO/src/run_jobs.sh $C/jobs_$f.txt $1
done
python $REPO/src/floor_sens.py est
