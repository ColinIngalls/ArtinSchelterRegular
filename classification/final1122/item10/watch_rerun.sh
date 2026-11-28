#!/bin/bash
# detached watcher (pc211): when the m2box rerun is done, run compare.py there and copy the results here (no commit).
D=$HOME/git/as-regular-project/final1122/item10/rerun_m2box
until ssh -o BatchMode=yes -o ConnectTimeout=20 m2box 'test -e ~/scratch/rerun1123/ALL_DONE && grep -q HOPF_REDO_DONE ~/scratch/rerun1123/runner.log'; do sleep 600; done
ssh m2box 'cd ~/scratch/rerun1123 && python3 compare.py > compare_stdout.txt 2>&1; cat runner.log >> compare_stdout.txt'
scp -q m2box:scratch/rerun1123/{compare.tsv,compare_summary.txt,compare_diff.txt,results.tsv,compare_stdout.txt,noseed.txt} $D/
echo "COMPARE_COPIED $(date)" >> $D/watch.log
