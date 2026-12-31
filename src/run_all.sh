#!/usr/bin/env bash
# Usage: bash src/run_all.sh [parallel]
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
P=${1:-64}; S=$REPO/src; W=$REPO/work; RES=$REPO/results_rerun; EX=$REPO/multilink/release/simulations/example
export REPO
[ -f $EX/parameters.json ] || { echo "run src/get_inputs.sh first"; exit 1; }
source $S/transformation.sh
mkdir -p $W/calibration/extra $W/calibration/fine_search $W/alternatives $W/classification $RES
export RESULTS=$RES; cp $REPO/results/targets.json $RES/

Rscript $S/variance_components.R
bash $S/dijkstra2023.sh
python $S/equiv_test.py $EX $REPO/multilink/release/multilink-v2.2.0.jar $W/equiv

bash $S/driver.sh $P $(seq 1 20)
python $S/rules.py $(seq 1 20)
python $S/null_count.py $RES/null_count.json
python $S/ana_t3.py $RES/t3_points_all.csv

python $S/explore_bg.py jobs $W/calibration/fine_search/jobs.txt; bash $S/run_jobs.sh $W/calibration/fine_search/jobs.txt $P
python $S/explore_bg.py est $W/calibration/fine_search/est.csv
python $S/explore_map.py jobs1 $W/calibration/extra/jobs1.txt; bash $S/run_jobs.sh $W/calibration/extra/jobs1.txt $P
python $S/explore_map.py est1 $RES/map.csv
python $S/explore_map.py jobs2 $RES/targets.json $W/calibration/extra/jobs2.txt; bash $S/run_jobs.sh $W/calibration/extra/jobs2.txt $P
python $S/explore_map.py est2 $RES/targets.json $RES/confirm.csv
python $S/explore_border.py jobs $W/calibration/extra/jobs3.txt; bash $S/run_jobs.sh $W/calibration/extra/jobs3.txt $P
python $S/explore_border.py est $RES/border.csv

python $S/cause_subj.py $P; python $S/cause_ana.py; python $S/cause_bound.py
python $S/explore_alt.py jobs $W/alternatives/jobs_alt.txt; bash $S/run_jobs.sh $W/alternatives/jobs_alt.txt $P
python $S/explore_alt.py est $RES/alt_est.csv $RES/alt_subj.csv.gz; python $S/alt_ana.py
python $S/confirm_alt.py jobs $W/alternatives/jobs_conf.txt $W/alternatives/jobs_confN.txt
bash $S/run_jobs.sh $W/alternatives/jobs_conf.txt $P; bash $S/run_jobs.sh $W/alternatives/jobs_confN.txt $P
python $S/confirm_alt.py est $RES/confirm_alt.csv
bash $S/run_floor.sh $P
bash $S/run_rt697.sh $P

python $S/disc.py points
for size in s30_16 s100_16 s100_48; do
  python $S/disc.py jobs $size 240
  bash $S/run_jobs.sh $W/classification/jobs_${size}_bs.txt $P; bash $S/run_jobs.sh $W/classification/jobs_${size}_br.txt $P
  python $S/disc.py collect $size
done
python $S/disc.py cls s30_16 s100_16 s100_48
python $S/s12_reach.py; python $S/why_sign.py; python $S/disc_by_strength.py s30_16 s100_16 s100_48
