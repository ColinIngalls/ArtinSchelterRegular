#!/bin/bash
# run_all.sh [P]: run jobs.tsv with P parallel slots (default 20). touch STOP to stop launching.
R=$HOME/scratch/rerun1123; cd $R
P=${1:-20}
echo "start $(date) P=$P" >> runner.log
cut -f1-6 jobs.tsv | xargs -P $P -L 1 bash $R/run_one.sh
echo "ALL_DONE $(date)" >> runner.log; touch ALL_DONE
