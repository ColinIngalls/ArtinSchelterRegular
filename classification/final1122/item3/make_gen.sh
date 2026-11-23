#!/bin/bash
# make_gen.sh J "U" (m2box, ~/scratch/classify): as make_stageRC.sh (stageC/J.m + K + R tails, and + K + KS tails) but
# with stage C method a) forced to the coordinate set U (fibre of degree 1 over a random integer point, found by
# ptsearch_tail.m) and DoHilbert := true.  Writes final1122/item3/gen/J.m, J_KS.m; run in stageRC/.
J=$1; U=$2; cd ~/scratch/classify; mkdir -p final1122/item3/gen
strip_quit() { sed '$ { /^quit;$/d }' "$1"; }
base() { strip_quit stageC/$J.m | awk -v U="$U" '/^U := \[\];$/ && !done {print "U := " U ";  // final1122 item 3: forced"; skip=3; done=1; next} skip > 0 {skip--; next} {print}'; }
{ base; strip_quit stageK_tail.m; cat stageR_tail.m; } > final1122/item3/gen/$J.m
{ base; strip_quit stageK_tail.m; cat stageKS_tail.m; } > final1122/item3/gen/${J}_KS.m
grep -c "forced" final1122/item3/gen/$J.m
