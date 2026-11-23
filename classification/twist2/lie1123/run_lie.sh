#!/bin/bash
J=$1; C=~/scratch/classify; W=$(pwd)
sed -e 's/^DoHilbert := true;/DoHilbert := false;/' $C/${SRC:-stageRC}/$J.m > $J.body.m
n=$(grep -n '^for rl in rels do printf "REL' $J.body.m | cut -d: -f1)
head -n $n $J.body.m > $J.lie.m
grep -v "^TW\|^NUP" $J.hdr >> $J.lie.m
echo "NU0 := [ $(grep '^NUP' $J.hdr | sed 's/NUP := \[ \[//; s/\].*//') ];" >> $J.lie.m
cat $W/cc_lie_tail.m >> $J.lie.m
cd $C/${RUNDIR:-${SRC:-stageRC}} && timeout ${2:-7200} magma -b $W/$J.lie.m < /dev/null > $W/$J.lie.log 2>&1
