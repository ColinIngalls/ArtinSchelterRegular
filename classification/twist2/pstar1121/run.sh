#!/bin/bash
J=$1; C=~/scratch/classify; W=$(pwd)
cp ../lie/$J.hdr .
sed -e "s/^DoHilbert := true;/DoHilbert := false;/" $C/stageC/$J.m > $J.body.m
n=$(grep -n "^for rl in rels do printf \"REL" $J.body.m | cut -d: -f1)
head -n $n $J.body.m > $J.pstar.m
grep -v "^TW\|^NUP" $J.hdr >> $J.pstar.m
echo "NU0 := [ $(grep "^NUP" $J.hdr | sed "s/NUP := \[ \[//; s/\].*//") ];" >> $J.pstar.m
cat cc_pstar_tail.m >> $J.pstar.m
cd $C/stageC && timeout 7200 magma -b $W/$J.pstar.m < /dev/null > $W/$J.pstar.log 2>&1
cd $W/../orbit && ./run_orbit.sh $J seed > /dev/null
