#!/bin/bash
# make_stageOb2.sh J HH2 KSRANK SEED (on m2box, in ~/scratch/classify): stageOb2/J.sSEED.m = stage-C part of stageK/J.m
# (or stageRC/J_KS.m) + expected generic HH2 / KS rank + stageOb2_tail.m (order-2 obstruction of the directions of
# Z outside Hom + B + KS, for positive-dimensional families).  Run in stageK/ (SolvePipeline.m).
J=$1; HH=$2; KSR=$3; SEED=${4:-1}; cd ~/scratch/classify; mkdir -p stageOb2
f=stageK/$J.m; [ -e $f ] || f=stageRC/${J}_KS.m
n=$(grep -n "^// ---- stage K tail" $f | cut -d: -f1); [ -n "$n" ] || { echo "$J: no stage K tail marker"; exit 1; }
{ head -$((n-1)) $f; echo "OBSEED := $SEED; OBEXP_HH2 := $HH; OBEXP_KS := $KSR;"; [ -n "$OB2STRAT" ] && echo "OB2STRAT := true; OB2STRATONLY := true;"; [ -n "$OB2NAK" ] && { echo "OB2NAK := true;"; python3 -c "import json; S={s['id']: s for s in json.load(open('strata.json'))}; print('ATOMS := %s;' % S[int('$J'[2:5])]['T'])"; }; cat stageOb2_tail.m; } > stageOb2/$J${OB2STRAT:+.strat}${OB2NAK:+.nak}.s$SEED.m
echo stageOb2/$J${OB2STRAT:+.strat}${OB2NAK:+.nak}.s$SEED.m
