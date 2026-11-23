#!/bin/bash
J=$1; C=~/scratch/classify; W=$(pwd)
sed -e 's/^DoHilbert := true;/DoHilbert := false;/' $C/stageC/$J.m > $J.body.m
n=$(grep -n '^for rl in rels do printf "REL' $J.body.m | cut -d: -f1)
head -n $n $J.body.m > $J.finaut.m
grep -v "^TW\|^NUP" $J.hdr >> $J.finaut.m
echo "NU0 := [ $(grep '^NUP' $J.hdr | sed 's/NUP := \[ \[//; s/\].*//') ];" >> $J.finaut.m
cat cc_finaut_tail.m >> $J.finaut.m
cd $C/stageC && timeout ${2:-7200} magma -b $W/$J.finaut.m < /dev/null > $W/$J.finaut.log 2>&1
