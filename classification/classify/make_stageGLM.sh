#!/bin/bash
# make_stageGLM.sh J [SEED=1] [MAXDEG=5] (on m2box, ~/scratch/classify): stageGLM/J.sSEED.m = stage-C part of stageK/J.m
# (or stageRC/J_KS.m, or stageC/J.m with DoHilbert forced false and its own tail cut) + stageGLM_tail.m.  Run in stageGLM/.
J=$1; SEED=${2:-1}; cd ~/scratch/classify; mkdir -p stageGLM
S=stageK/$J.m; [ -f $S ] || S=stageRC/${J}_KS.m; [ -f $S ] || S=stageC/$J.m; [ -f $S ] || { echo "$J: no job"; exit 1; }
n=$(grep -n "^// ---- stage K tail" $S | head -1 | cut -d: -f1)
if [ -z "$n" ]; then n=$(grep -n "^for rl in rels do" $S | head -1 | cut -d: -f1); fi
[ -n "$n" ] || { echo "$J: no cut marker in $S"; exit 1; }
{ head -$((n-1)) $S | sed 's/^DoHilbert := true;/DoHilbert := false;/'; echo "GLSEED := $SEED; GLMAXDEG := ${3:-5};"; cat stageGLM_tail.m; } > stageGLM/$J.s$SEED.m
echo stageGLM/$J.s$SEED.m
