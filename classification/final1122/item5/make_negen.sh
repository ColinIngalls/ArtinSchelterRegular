#!/bin/bash
# make_negen.sh J (m2box, ~/scratch/classify): generic normal element + Ore-degeneration search -> final1122/item5/negen/J.negen.m
J=$1; cd ~/scratch/classify; mkdir -p final1122/item5/negen
S=stageK/$J.m; [ -f $S ] || S=stageRC/${J}_KS.m
n=$(grep -n "^// ---- stage K tail" $S | cut -d: -f1)
strip_quit() { sed '$ { /^quit;$/d }' "$1"; }
{ head -$((n-1)) $S; echo "LMAX := 3;"; strip_quit stageK_tail.m; strip_quit stageR_tail.m; cat final1122/item5/stageNEgen_tail.m; cat final1122/item5/stageDOM_gen_tail.m; } > final1122/item5/negen/$J.negen.m
