#!/bin/bash
# make_stagePB.sh J [SEED=1] [EXTRA magma assignments] (on m2box, in ~/scratch/classify): stagePB/J.sSEED.m = stage-C part
# of stageK/J.m (or stageRC/J_KS.m) + PBSEED + EXTRA + stagePB_tail.m (Koszul certificate at a random point).  Run in stageK/.
J=$1; SEED=${2:-1}; cd ~/scratch/classify; mkdir -p stagePB
S=stageK/$J.m; [ -f $S ] || S=stageRC/${J}_KS.m; [ -f $S ] || { echo "$J: no stage-K job"; exit 1; }
n=$(grep -n "^// ---- stage K tail" $S | cut -d: -f1); [ -n "$n" ] || { echo "$J: no stage K tail marker"; exit 1; }
{ head -$((n-1)) $S; echo "PBSEED := $SEED; $3"; cat stagePB_tail.m; } > stagePB/$J.s$SEED.m
echo stagePB/$J.s$SEED.m
