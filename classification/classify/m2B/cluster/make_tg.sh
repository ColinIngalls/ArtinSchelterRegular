#!/bin/bash
# make_tg.sh J (on m2box, in ~/scratch/classify/m2B/cluster): two-generator filter data for the M2 importers ->
# mats/J.tg (M2VARS, M2TG a b i r nr nc + M2ROW lines; see m2b_tg_tail.m).  Needs tmp/J.hdr (from make_mat.sh).
J=$1; cd ~/scratch/classify/m2B/cluster; mkdir -p mats tmp
[ -s mats/$J.tg ] && exit 0
[ -s tmp/$J.hdr ] || { echo "D := 4; NR := 16; NRel := 6;"; sed '/^\/\/ Stage B: fibre/,$d' ../../stageB/$J.m | grep -v '^D := '; } > tmp/$J.hdr
{ cat tmp/$J.hdr; cat m2b_tg_tail.m; } > tmp/${J}_tg.m
( cd tmp && timeout 3600 nice -n 5 magma -b ${J}_tg.m < /dev/null > $J.tgout 2>&1 )
if grep -q '^M2VARS' tmp/$J.tgout && ! grep -qi 'error' tmp/$J.tgout; then
  grep -E "^M2(VARS|TG|ROW)" tmp/$J.tgout | sed 's/v\[\([0-9]*\)\]/v_\1/g; s/\bz\b/zz/g' > mats/$J.tg.tmp && mv mats/$J.tg.tmp mats/$J.tg
  echo "$J ok $(grep -c '^M2TG' mats/$J.tg) restricted blocks"
else echo "$J FAILED"; fi
