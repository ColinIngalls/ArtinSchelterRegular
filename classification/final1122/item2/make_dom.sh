#!/bin/bash
# make_dom.sh J SEED LMAX (m2box, ~/scratch/classify): untwisted Ore-degeneration search (stageDOM_pt_tail.m) at a
# random point (NESEED = SEED) with weights in [0..LMAX]^4 -> final1122/item2/jobs5/J.sSEED.dom.m
J=$1; SEED=$2; LM=$3; cd ~/scratch/classify; mkdir -p final1122/item2/jobs5
S=stageK/$J.m; [ -f $S ] || S=stageRC/${J}_KS.m
n=$(grep -n "^// ---- stage K tail" $S | cut -d: -f1)
strip_quit() { sed '$ { /^quit;$/d }' "$1"; }
{ head -$((n-1)) $S; echo "NESEED := $SEED; LMAX := $LM;"; strip_quit stageK_tail.m; strip_quit stageR_tail.m; cat stageDOM_pt_tail.m; } > final1122/item2/jobs5/$J.s$SEED.dom.m
