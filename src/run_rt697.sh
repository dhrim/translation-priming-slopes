#!/usr/bin/env bash
# Usage: bash run_rt697.sh <parallel>
set -uo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
export REPO OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 R_NUM_THREADS=1
mkdir -p $REPO/work/checks/rt697
python $REPO/src/rt697.py prep || exit 1
xargs -P $1 -I{} bash -c '[ -f {}/summary.json ] || Rscript $REPO/src/summarize.R {} > {}/sum.log 2>&1 || echo "FAIL {}"' < $REPO/work/checks/rt697/runs.txt
python $REPO/src/rt697.py est
