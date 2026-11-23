#!/bin/bash
J=$1; C=~/scratch/classify; W=$(pwd)
sed -e 's/^DoHilbert := true;/DoHilbert := false;/' $C/stageC/$J.m > $J.body.m
n=$(grep -n '^for rl in rels do printf "REL' $J.body.m | cut -d: -f1)
head -n $n $J.body.m > $J.param.m
grep -v "^TW\|^NUP" $J.hdr >> $J.param.m
echo "NU0 := [ $(grep '^NUP' $J.hdr | sed 's/NUP := \[ \[//; s/\].*//') ];" >> $J.param.m
cat cc_param_tail.m >> $J.param.m
cd $C/stageC && timeout ${2:-7200} magma -b $W/$J.param.m < /dev/null > $W/$J.param.log 2>&1
