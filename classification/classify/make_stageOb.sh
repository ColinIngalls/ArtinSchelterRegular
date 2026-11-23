#!/bin/bash
# make_stageOb.sh J MODE SEED [ORDER=2] (on m2box, in ~/scratch/classify): stageOb/J.MODE.sSEED.m = stage-C part of stageK/J.m
# (everything before "// ---- stage K tail") + OBMODE/OBSEED + stageOb_tail.m.  Run in stageK/ (SolvePipeline.m).
J=$1; MODE=${2:-hh2}; SEED=${3:-1}; ORD=${4:-2}; cd ~/scratch/classify; mkdir -p stageOb
n=$(grep -n "^// ---- stage K tail" stageK/$J.m | cut -d: -f1); [ -n "$n" ] || { echo "$J: no stage K tail marker"; exit 1; }
{ head -$((n-1)) stageK/$J.m; echo "OBMODE := \"$MODE\"; OBSEED := $SEED; OBORDER := $ORD;"; [ -n "$OBPRINT" ] && echo "OBPRINT := true;"; cat stageOb_tail.m; } > stageOb/$J.$MODE.s$SEED.m
echo stageOb/$J.$MODE.s$SEED.m
