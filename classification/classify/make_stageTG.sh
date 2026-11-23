#!/bin/bash
# make_stageTG.sh J (on m2box, in ~/scratch/classify): stageTG/J.m = stage-C part of stageK/J.m (or stageRC/J_KS.m) +
# stageK_tail.m + stageTG_tail.m (two-generator lemma on R at the generic point).  Run in stageK/.
J=$1; cd ~/scratch/classify; mkdir -p stageTG
S=stageK/$J.m; [ -f $S ] || S=stageRC/${J}_KS.m; [ -f $S ] || { echo "$J: no stage-K job"; exit 1; }
n=$(grep -n "^// ---- stage K tail" $S | cut -d: -f1); [ -n "$n" ] || { echo "$J: no stage K tail marker"; exit 1; }
strip_quit() { sed '$ { /^quit;$/d }' "$1"; }
{ head -$((n-1)) $S; strip_quit stageK_tail.m; cat stageTG_tail.m; } > stageTG/$J.m
echo stageTG/$J.m
