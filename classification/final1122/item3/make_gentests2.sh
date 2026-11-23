#!/bin/bash
# make_gentests2.sh J (m2box, ~/scratch/classify): as make_gentests.sh but without expected HH2/KS values
# (the BAD_POINT guards are dropped: the point KS rank is read off OB2DIMS) and with DoHilbert := false.
J=$1; cd ~/scratch/classify; mkdir -p final1122/item3/genjobs
f=final1122/item3/gen/${J}_KS.m
n=$(grep -n "^// ---- stage K tail" $f | cut -d: -f1)
strip_quit() { sed '$ { /^quit;$/d }' "$1"; }
nochk() { sed 's/^if Nrows(L3) ne 20 or dimZ - rB ne OBEXP_HH2 then/if Nrows(L3) ne 20 then/; s/^if rHM - rH - rB ne OBEXP_KS then/if false then/' "$1"; }
hd() { head -$((n-1)) $f | sed '2s/^DoHilbert := true;.*/DoHilbert := false;/'; }
P=final1122/item3/genjobs/$J
for s in 1 2; do
  { hd; echo "OBSEED := $s; OBEXP_HH2 := -1; OBEXP_KS := -1;"; nochk stageTw_tail.m; } > $P.tw.s$s.m
  { hd; echo "OBSEED := $s; OBEXP_HH2 := -1; OBEXP_KS := -1;"; nochk stageOb2_tail.m; } > $P.ob2.s$s.m
done
{ hd; echo "NESEED := 1;"; strip_quit stageK_tail.m; strip_quit stageR_tail.m; cat stageNE_tail.m; } > $P.ne.m
{ hd; echo "QCSEED := 1;"; strip_quit stageK_tail.m; strip_quit stageR_tail.m; cat stageQC_tail.m; } > $P.qc.m
{ hd; echo "LMAX := 3;"; strip_quit stageK_tail.m; strip_quit stageR_tail.m; cat final1122/item5/stageDOM_gen_tail.m; } > $P.domgen.m
grep -c "OBEXP_KS then" $P.ob2.s1.m
