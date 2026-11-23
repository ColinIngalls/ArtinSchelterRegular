#!/bin/bash
# run_elimtest.sh names...: sequentially, 30 min each, VERDICT + ELIM lines -> elimtest/summary.txt
cd ~/scratch/classify/elimtest
for n in "$@"; do
  timeout 1800 nice -n 5 magma -b $n.m < /dev/null > $n.log 2>&1
  echo "== $n rc=$?" >> summary.txt; grep -E "VERDICT|ELIM|rror" $n.log | head -12 >> summary.txt
done
echo DONE >> summary.txt
