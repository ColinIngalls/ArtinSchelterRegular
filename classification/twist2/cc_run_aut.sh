#!/bin/bash
# usage (on m2box, in ~/scratch/classify/twistaut): cc_run_aut.sh J   (J.hdr made by cc_make_aut.py)
J=$1
C=~/scratch/classify
sed -e 's/^DoHilbert := true;/DoHilbert := false;/' $C/stageC/$J.m > $J.body.m
n=$(grep -n '^for rl in rels do printf "REL' $J.body.m | cut -d: -f1)
head -n $n $J.body.m > $J.aut.m
cat $J.hdr cc_aut_tail.m >> $J.aut.m
# the stage C script loads files relative to stageC/
cd $C/stageC && timeout ${2:-7200} magma -b $C/twistaut/$J.aut.m < /dev/null > $C/twistaut/$J.aut.log 2>&1
