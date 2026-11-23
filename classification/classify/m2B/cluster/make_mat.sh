#!/bin/bash
# make_mat.sh J (on m2box, in ~/scratch/classify/m2B/cluster): Magma matrix-export step of stage-B combo J
# -> mats/J.mat (M2VARS, CYC, M2BLOCK/M2ROW, M2ZERO lines), input for m2b_primes_mat.m2.
J=$1; cd ~/scratch/classify/m2B/cluster; mkdir -p mats tmp
[ -s mats/$J.mat ] && exit 0
{ echo "D := 4; NR := 16; NRel := 6;"; sed '/^\/\/ Stage B: fibre/,$d' ../../stageB/$J.m | grep -v '^D := '; } > tmp/$J.hdr
{ cat tmp/$J.hdr; cat m2b_mat_tail.m; } > tmp/${J}_mat.m
( cd tmp && timeout 3600 nice -n 5 magma -b ${J}_mat.m < /dev/null > $J.matout 2>&1 )
if grep -q '^M2VARS' tmp/$J.matout && grep -q '^M2ZERO' tmp/$J.matout && ! grep -q 'error' tmp/$J.matout; then
  { grep '^M2VARS' tmp/$J.matout; grep '^M2CYC' tmp/$J.matout | sed 's/^M2CYC /CYC /; s/\$\.1/zz/g'; grep -E "^M2(BLOCK|ROW|ZERO|TWO)" tmp/$J.matout; } \
    | sed 's/v\[\([0-9]*\)\]/v_\1/g; s/\bz\b/zz/g' > mats/$J.mat.tmp && mv mats/$J.mat.tmp mats/$J.mat
  echo "$J ok $(wc -c < mats/$J.mat) bytes"
else echo "$J FAILED"; fi
