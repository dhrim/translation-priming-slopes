#!/usr/bin/env bash
# Usage: bash src/quick_check.sh [parallel] [seeds, 1-40]
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd); cd "$REPO"; export REPO
P=${1:-4}; N=${2:-2}
[ -d multilink/release ] || { echo "run src/get_inputs.sh first"; exit 1; }
source src/transformation.sh
mkdir -p work/check
python src/quick_check.py jobs work/check/jobs.txt "$N"
bash src/run_jobs.sh work/check/jobs.txt "$P"
python src/quick_check.py compare "$N"
