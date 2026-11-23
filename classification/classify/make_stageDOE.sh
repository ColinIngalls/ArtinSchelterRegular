#!/bin/bash
# make_stageDOE.sh J [SEED=1] (on m2box, in ~/scratch/classify): stageDOE/J.sSEED.m = stage-C part of stageK/J.m (or
# stageRC/J_KS.m) + DOESEED + stageK_tail.m + stageR_tail.m + stageDOE_tail.m (double Ore extension test
# at a random specialisation).  Run in stageK/: run_stage_list.sh stageK LIST P TIMEOUT with names ../stageDOE/J.sSEED.
J=$1; SEED=${2:-1}; cd ~/scratch/classify; mkdir -p stageDOE
S=stageK/$J.m; [ -f $S ] || S=stageRC/${J}_KS.m; [ -f $S ] || { echo "$J: no stage-K job"; exit 1; }
n=$(grep -n "^// ---- stage K tail" $S | cut -d: -f1); [ -n "$n" ] || { echo "$J: no stage K tail marker"; exit 1; }
strip_quit() { sed '$ { /^quit;$/d }' "$1"; }
{ head -$((n-1)) $S; echo "DOESEED := $SEED;"; strip_quit stageK_tail.m; strip_quit stageR_tail.m; cat stageDOE_tail.m; } > stageDOE/$J.s$SEED.m
echo stageDOE/$J.s$SEED.m
