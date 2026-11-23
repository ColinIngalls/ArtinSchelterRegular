#!/bin/bash
J=$1; C=~/scratch/classify
sed -e 's/^DoHilbert := true;/DoHilbert := false;/' $C/stageC/$J.m > $J.body.m
n=$(grep -n '^for rl in rels do printf "REL' $J.body.m | cut -d: -f1)
head -n $n $J.body.m > $J.lie.m
grep -v "^TW\|^NUP" $J.hdr >> $J.lie.m
echo "NU0 := [ $(grep '^NUP' $J.hdr | sed 's/NUP := \[ \[//; s/\].*//') ];" >> $J.lie.m
cat cc_lie_tail.m >> $J.lie.m
cd $C/stageC && timeout ${2:-7200} magma -b $C/twistaut/$J.lie.m < /dev/null > $C/twistaut/$J.lie.log 2>&1
