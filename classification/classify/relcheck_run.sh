#!/bin/bash
# relcheck_run.sh LABEL : run relcheck/LABEL.m in the source dir of its family (relname/relname_list.txt: old label,
# family, dir -- looked up by family, since the labels there predate the F83 = F84 merge of 2026-11-28)
cd ~/scratch/classify
N=$(awk -v L=$1 '$1==L{print $2}' relcheck/labels.txt)
D=$(awk -v N=$N '$2==N{print $3}' relname/relname_list.txt)
cd $D && timeout 21600 nice -n 10 magma ../relcheck/$1.m < /dev/null > ../relcheck/$1.log 2>&1
grep EXACTCHECK ../relcheck/$1.log || echo "EXACTCHECK $1 FAILED_RUN"
