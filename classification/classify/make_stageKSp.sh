#!/bin/bash
# make_stageKSp.sh J [SEED=1] (on m2box, in ~/scratch/classify): stageKSp/J.sSEED.m = stage-C part of stageK/J.m
# (or stageRC/J_KS.m) + KSPSEED + stageKSp_tail.m (KS test at a random specialisation).  Run in stageK/.
J=$1; SEED=${2:-1}; cd ~/scratch/classify; mkdir -p stageKSp
S=stageK/$J.m; [ -f $S ] || S=stageRC/${J}_KS.m; [ -f $S ] || { echo "$J: no stage-K job"; exit 1; }
n=$(grep -n "^// ---- stage K tail" $S | cut -d: -f1); [ -n "$n" ] || { echo "$J: no stage K tail marker"; exit 1; }
{ head -$((n-1)) $S; echo "KSPSEED := $SEED;"; cat stageKSp_tail.m; } > stageKSp/$J.s$SEED.m
echo stageKSp/$J.s$SEED.m
