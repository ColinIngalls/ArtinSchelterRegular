#!/bin/bash
# make_stageHp.sh J [SEED=1] [HPMAX=8] (on m2box, in ~/scratch/classify): stageHp/J.sSEED.m = stage-C part of stageK/J.m
# (or stageRC/J_KS.m) + HPSEED, HPMAX + stageHp_tail.m (Hilbert series to degree HPMAX at a random specialisation).  Run in stageK/.
J=$1; SEED=${2:-1}; cd ~/scratch/classify; mkdir -p stageHp
S=stageK/$J.m; [ -f $S ] || S=stageRC/${J}_KS.m; [ -f $S ] || { echo "$J: no stage-K job"; exit 1; }
n=$(grep -n "^// ---- stage K tail" $S | cut -d: -f1); [ -n "$n" ] || { echo "$J: no stage K tail marker"; exit 1; }
{ head -$((n-1)) $S; echo "HPSEED := $SEED; HPMAX := ${3:-8};"; cat stageHp_tail.m; } > stageHp/$J.s$SEED.m
echo stageHp/$J.s$SEED.m
