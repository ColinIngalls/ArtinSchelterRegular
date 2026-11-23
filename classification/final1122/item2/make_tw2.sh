#!/bin/bash
# make_tw.sh J TAG "TWG" (m2box, ~/scratch/classify): twisted stage-K source stageK_tw/J.TAG.m = stageK/J.m with
# twist_block.m inserted before the stage-K tail marker; then NE (with K+R tails), QC and KM jobs in final1122/item2/.
J=$1; TAG=$2; G=$3; cd ~/scratch/classify; mkdir -p stageK_tw final1122/item2/jobs
S=stageK/$J.m; [ -f $S ] || S=stageRC/${J}_KS.m
n=$(grep -n "^// ---- stage K tail" $S | cut -d: -f1)
T=stageK_tw/$J.$TAG.m
{ head -$((n-1)) $S; echo "${VAR:-TWG} := $G;"; cat final1122/item2/${BLOCK:-twist_block.m}; tail -n +$n $S; } > $T
strip_quit() { sed '$ { /^quit;$/d }' "$1"; }
P=final1122/item2/jobs/$J.$TAG
{ head -$((n-1)) $S; echo "${VAR:-TWG} := $G;"; cat final1122/item2/${BLOCK:-twist_block.m}; echo "NESEED := 1;"; strip_quit stageK_tail.m; strip_quit stageR_tail.m; cat stageNE_tail.m; } > $P.ne.m
{ head -$((n-1)) $S; echo "${VAR:-TWG} := $G;"; cat final1122/item2/${BLOCK:-twist_block.m}; echo "QCSEED := 1;"; strip_quit stageK_tail.m; strip_quit stageR_tail.m; cat stageQC_tail.m; } > $P.qc.m
{ head -$((n-1)) $S; echo "${VAR:-TWG} := $G;"; cat final1122/item2/${BLOCK:-twist_block.m}; echo "KMSEED := 1; KMDEG := 11;"; cat stageKM_tail.m; } > $P.km.m
ls $P.*.m
# extra (2nd round): DOM weight search at the point NEVALS, and KM with KMDEG 17
if [ -n "$4" ]; then
{ head -$((n-1)) $S; echo "${VAR:-TWG} := $G;"; cat final1122/item2/${BLOCK:-twist_block.m}; echo "NESEED := 1; NEVALS := $4;"; strip_quit stageK_tail.m; strip_quit stageR_tail.m; cat stageDOM_pt_tail.m; } > $P.dom.m
{ head -$((n-1)) $S; echo "${VAR:-TWG} := $G;"; cat final1122/item2/${BLOCK:-twist_block.m}; echo "KMSEED := 1; KMDEG := 17;"; cat stageKM_tail.m; } > $P.km17.m
fi
