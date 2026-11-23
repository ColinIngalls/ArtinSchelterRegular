#!/bin/bash
# make_stageRC.sh J... (on m2box, in ~/scratch/classify): K+R route for components whose stage-C job timed out
# (as done by hand for st046_1, st056_1, st072_2211_1 on 09-30): skip the Hilbert check (DoHilbert := false) and go
# straight to the certificates at the generic point.  Writes
#   stageRC/J.m    = stageC/J.m + stageK_tail.m + stageR_tail.m   (KVERDICT, RVERDICT)
#   stageRC/J_KS.m = stageC/J.m + stageK_tail.m + stageKS_tail.m  (KVERDICT, KSVERDICT; same as a scheduler K job)
# Run in stageRC/ (SolvePipeline.m, param_elim.m there), e.g. run_stage_list.sh stageRC LIST P TIMEOUT.
cd ~/scratch/classify; mkdir -p stageRC
strip_quit() { sed '$ { /^quit;$/d }' "$1"; }
for J in "$@"; do
  C=stageC/$J.m; [ -f $C ] || { echo "$J: no $C"; continue; }
  grep -q '^DoHilbert := true;$' $C || { echo "$J: no DoHilbert line"; continue; }
  base() { strip_quit $C | sed 's/^DoHilbert := true;$/DoHilbert := false;/'; }
  { base; strip_quit stageK_tail.m; cat stageR_tail.m; } > stageRC/$J.m
  { base; strip_quit stageK_tail.m; cat stageKS_tail.m; } > stageRC/${J}_KS.m
  echo "stageRC/$J.m stageRC/${J}_KS.m"
done
