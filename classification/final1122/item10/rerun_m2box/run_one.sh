#!/bin/bash
# run_one.sh ORDER GROUP REL SEED ORIG CAP : rerun one Magma job with its original seed, from lib/ (identical
# SolvePipeline.m + param_elim.m), log to out/<REL>.log; one line per job in results.tsv. Stops at DEADLINE.
R=$HOME/scratch/rerun1123; C=$HOME/scratch/classify
ord=$1; g=$2; rel=$3; seed=$4; orig=$5; cap=$6
[ -e $R/STOP ] && exit 0
now=$(date +%s); dl=$(date -d "$(cat $R/DEADLINE)" +%s); left=$((dl-now))
if [ $left -lt 120 ]; then printf '%s\t%s\t%s\tSKIPPED_DEADLINE\t0\t%s\n' "$ord" "$g" "$rel" "$orig" >> $R/results.tsv; exit 0; fi
[ $cap -gt $left ] && cap=$left
out=$R/out/${rel%.m}.log; mkdir -p "$(dirname "$out")"
cd $R/lib
t0=$(date +%s.%N)
nice -n 5 timeout -k 60 $cap magma -S $seed "$C/$rel" < /dev/null > "$out" 2>&1
rc=$?
el=$(echo "$(date +%s.%N) - $t0" | bc)
st=OK; [ $rc -eq 124 -o $rc -eq 137 ] && st=TIMEOUT; [ $rc -ne 0 -a $st = OK ] && st=RC$rc
printf '%s\t%s\t%s\t%s\t%.1f\t%s\n' "$ord" "$g" "$rel" "$st" "$el" "$orig" >> $R/results.tsv
