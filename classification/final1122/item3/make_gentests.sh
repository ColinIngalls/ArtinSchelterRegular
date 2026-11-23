#!/bin/bash
# make_gentests.sh J HH2 KSRANK (m2box, ~/scratch/classify): from the generic-point job final1122/item3/gen/J_KS.m
# (stage C with forced projection + K + KS tails) build tw / ob2 (2 seeds) and NE/QC/KM/DOM certificate jobs in
# final1122/item3/genjobs/.  Run in stageRC/.
J=$1; HH=$2; KSR=$3; cd ~/scratch/classify; mkdir -p final1122/item3/genjobs
f=final1122/item3/gen/${J}_KS.m
n=$(grep -n "^// ---- stage K tail" $f | cut -d: -f1)
strip_quit() { sed '$ { /^quit;$/d }' "$1"; }
P=final1122/item3/genjobs/$J
for s in 1 2; do
  { head -$((n-1)) $f; echo "OBSEED := $s; OBEXP_HH2 := $HH; OBEXP_KS := $KSR;"; cat stageTw_tail.m; } > $P.tw.s$s.m
  { head -$((n-1)) $f; echo "OBSEED := $s; OBEXP_HH2 := $HH; OBEXP_KS := $KSR;"; cat stageOb2_tail.m; } > $P.ob2.s$s.m
done
{ head -$((n-1)) $f; echo "NESEED := 1;"; strip_quit stageK_tail.m; strip_quit stageR_tail.m; cat stageNE_tail.m; } > $P.ne.m
{ head -$((n-1)) $f; echo "QCSEED := 1;"; strip_quit stageK_tail.m; strip_quit stageR_tail.m; cat stageQC_tail.m; } > $P.qc.m
{ head -$((n-1)) $f; echo "LMAX := 3;"; strip_quit stageK_tail.m; strip_quit stageR_tail.m; cat final1122/item5/stageDOM_gen_tail.m; } > $P.domgen.m
ls $P.*
