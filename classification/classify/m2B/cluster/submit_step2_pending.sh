#!/bin/bash
# submit_step2_pending.sh (fir login node): one small Slurm array for every finished step-1 result
# without a step-2 result (or a queued step-2 task).
cd ~/scratch/asreg; mkdir -p slurm
T=tasks_step2_$(date +%m%d_%H%M%S).txt; : > $T
for p in out/*.primes; do
  case $p in *.final.primes) continue;; esac
  b=$(basename $p .primes); J=${b%.*}; M=${b##*.}
  grep -q '^DONE' $p || continue
  [ -s out/$J.$M.final.primes ] || [ -e out/$J.$M.step2.queued ] && continue
  [ -s mats/$J.mat ] || continue
  echo "$J $M" >> $T; touch out/$J.$M.step2.queued
done
n=$(grep -c . $T)
if [ $n -gt 0 ]; then
  sbatch --account=def-cingalls-ab --array=1-$n --cpus-per-task=1 --mem=16G --time=2:00:00 \
    --job-name=step2 --output=slurm/%x-%A_%a.out --export=ALL,TASKS=$T run_step2.sh | grep Submitted
  echo "step2: $n tasks"
else rm -f $T; fi
