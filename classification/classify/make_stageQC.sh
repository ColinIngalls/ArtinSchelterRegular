#!/bin/bash
# make_stageQC.sh J [SEED=1] (on m2box, in ~/scratch/classify): stageQC/J.sSEED.m = stage-C part of stageK/J.m (or
# stageRC/J_KS.m) + QCSEED + stageK_tail.m + stageR_tail.m + stageQC_tail.m (graded skew Clifford certificate
# at a random specialisation).  Run in stageK/: run_stage_list.sh stageK LIST P TIMEOUT with names ../stageQC/J.sSEED.
J=$1; SEED=${2:-1}; cd ~/scratch/classify; mkdir -p stageQC
S=stageK/$J.m; [ -f $S ] || S=stageRC/${J}_KS.m; [ -f $S ] || { echo "$J: no stage-K job"; exit 1; }
n=$(grep -n "^// ---- stage K tail" $S | cut -d: -f1); [ -n "$n" ] || { echo "$J: no stage K tail marker"; exit 1; }
strip_quit() { sed '$ { /^quit;$/d }' "$1"; }
{ head -$((n-1)) $S; echo "QCSEED := $SEED;"; strip_quit stageK_tail.m; strip_quit stageR_tail.m; cat stageQC_tail.m; } > stageQC/$J.s$SEED.m
echo stageQC/$J.s$SEED.m
