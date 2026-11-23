#!/bin/bash
# make_gens.sh J (on m2box, in ~/scratch/classify/m2B/cluster): Magma gens step of stage B combo J
# -> gens/J.gens (M2 input: M2VARS line, CYC line, generators), same format as run_m2b.sh writes.
J=$1; cd ~/scratch/classify/m2B/cluster; mkdir -p gens tmp
[ -s gens/$J.gens ] && exit 0
{ echo "D := 4; NR := 16; NRel := 6;"; sed '/^\/\/ Stage B: fibre/,$d' ../../stageB/$J.m | grep -v '^D := '; } > tmp/$J.hdr
{ cat tmp/$J.hdr; cat m2b_gens_tail.m; } > tmp/${J}_gens.m
( cd tmp && timeout 3600 nice -n 5 magma -b ${J}_gens.m < /dev/null > $J.magmaout 2>&1 )
if grep -q '^M2VARS' tmp/$J.magmaout && grep -q '^M2GEN' tmp/$J.magmaout && ! grep -q 'error' tmp/$J.magmaout; then
  { grep '^M2VARS' tmp/$J.magmaout; grep '^M2CYC' tmp/$J.magmaout | sed 's/^M2CYC /CYC /; s/\$\.1/zz/g'; grep '^M2GEN' tmp/$J.magmaout | sed 's/^M2GEN //'; } \
    | sed 's/v\[\([0-9]*\)\]/v_\1/g; s/\bz\b/zz/g' > gens/$J.gens.tmp && mv gens/$J.gens.tmp gens/$J.gens
  echo "$J ok $(wc -l < gens/$J.gens) lines"
else echo "$J FAILED"; fi
