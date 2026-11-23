#!/bin/bash
# make_ugs.sh SRC (m2box, ~/scratch/classify): ug_split/SRC.ugs.m = stage-C part of the Ug job stageUg/SRC__112.ug.m
# + stageUgS_tail.m with the stage-C generators of st112_222_{8g1,8g2,10g1,10g2} (renamed c->cT, s1->sT, z->zT).
S=$1; mkdir -p ug_split; src=stageUg/${S}__112.ug.m
n=$(grep -n '^// ---- stage Ug tail' $src | cut -d: -f1)
T=$(for J in 8g1 8g2 10g1 10g2; do g=$(grep '^Gens := ' stageC/st112_222_$J.m | sed 's/^Gens := //; s/;$//' | sed -E 's/\bc\[/cT[/g; s/\bs1\b/sT/g; s/\bz\b/zT/g'); echo "  <\"st112_222_$J\", [ RT | ${g#[} >,"; done)
T="TargetsT := [*
${T%,}
*];"
printf '%s\n' "$T" > ug_split/targets.tmp
{ head -n $((n-1)) $src; python3 -c "import sys; t=open('ug_split/stageUgS_tail.m').read(); sys.stdout.write(t.replace('%TARGETS%', open('ug_split/targets.tmp').read()))"; } > ug_split/$S.ugs.m
echo ug_split/$S.ugs.m
