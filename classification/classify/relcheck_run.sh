#!/bin/bash
# run_relcheck.sh LABEL : run relcheck/LABEL.m in its source dir (from relname_list.txt)
cd ~/scratch/classify
D=$(awk -v L=$1 '$1==L{print $3}' relname/relname_list.txt)
cd $D && timeout 21600 nice -n 10 magma ../relcheck/$1.m < /dev/null > ../relcheck/$1.log 2>&1
grep EXACTCHECK ../relcheck/$1.log || echo "EXACTCHECK $1 FAILED_RUN" 
