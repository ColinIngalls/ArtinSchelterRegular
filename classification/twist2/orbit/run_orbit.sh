#!/bin/bash
# run_orbit.sh J TAG [VALS]   (on m2box, in ~/scratch/classify/twistaut/orbit)
J=$1; TAG=$2; C=~/scratch/classify; W=$(pwd)
sed -e 's/^DoHilbert := true;/DoHilbert := false;/' $C/stageC/$J.m > $J.body.m
n=$(grep -n '^for rl in rels do printf "REL' $J.body.m | cut -d: -f1)
head -n $n $J.body.m > $J.$TAG.m
[ -n "$3" ] && echo "VALS := $3;" >> $J.$TAG.m
cat cc_orbit_tail.m >> $J.$TAG.m
cd $C/stageC && timeout 3600 magma -b $W/$J.$TAG.m < /dev/null > $W/$J.$TAG.log 2>&1
grep "ORBIT" $W/$J.$TAG.log
