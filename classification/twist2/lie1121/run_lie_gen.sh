#!/bin/bash
J=$1; C=~/scratch/classify; W=$(pwd)
sed -e 's/^DoHilbert := true;/DoHilbert := false;/' $C/stageC/$J.m > $J.body.m
n=$(grep -n '^for rl in rels do printf "REL' $J.body.m | cut -d: -f1)
head -n $n $J.body.m > $J.liegen.m
grep -v "^TW\|^NUP" $J.hdr >> $J.liegen.m
echo "NU0 := [ $(grep '^NUP' $J.hdr | sed 's/NUP := \[ \[//; s/\].*//') ];" >> $J.liegen.m
cat $W/cc_lie_gen_tail.m >> $J.liegen.m
cd $C/stageC && timeout ${2:-7200} magma -b $W/$J.liegen.m < /dev/null > $W/$J.liegen.log 2>&1
