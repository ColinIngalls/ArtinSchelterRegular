#!/bin/bash
# make_stageNE_pt.sh J TAG "NEVALS" (on m2box, ~/scratch/classify): stageNE/J.TAG.m = stage NE at the given point,
# NEVALS a Magma list per level of Ft, e.g. "[* [10,49,28,46,41,44] *]" or "[* [10,49,28], [1] *]".
J=$1; TAG=$2; V=$3; cd ~/scratch/classify; mkdir -p stageNE
S=stageK/$J.m; [ -f $S ] || S=stageRC/${J}_KS.m; [ -f $S ] || { echo "$J: no stage-K job"; exit 1; }
n=$(grep -n "^// ---- stage K tail" $S | cut -d: -f1); [ -n "$n" ] || { echo "$J: no stage K tail marker"; exit 1; }
strip_quit() { sed '$ { /^quit;$/d }' "$1"; }
{ head -$((n-1)) $S; echo "NESEED := 1; NEVALS := $V;"; strip_quit stageK_tail.m; strip_quit stageR_tail.m; cat stageDOM_pt_tail.m; } > stageNE/$J.$TAG.m
echo stageNE/$J.$TAG.m
