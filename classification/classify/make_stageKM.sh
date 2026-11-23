#!/bin/bash
# make_stageKM.sh J [SEED=1] [KMDEG=11] (on m2box, in ~/scratch/classify): stageKM/J.sSEED.m = stage-C part of stageK/J.m
# (or stageRC/J_KS.m) + KMSEED, KMDEG + stageKM_tail.m (Koszul complex exactness at a random point).  Run in stageK/.
J=$1; SEED=${2:-1}; cd ~/scratch/classify; mkdir -p stageKM
S=stageK/$J.m; [ -f $S ] || S=stageRC/${J}_KS.m; [ -f $S ] || { echo "$J: no stage-K job"; exit 1; }
n=$(grep -n "^// ---- stage K tail" $S | cut -d: -f1); [ -n "$n" ] || { echo "$J: no stage K tail marker"; exit 1; }
{ head -$((n-1)) $S; echo "KMSEED := $SEED; KMDEG := ${3:-11};"; cat stageKM_tail.m; } > stageKM/$J.s$SEED.m
echo stageKM/$J.s$SEED.m
