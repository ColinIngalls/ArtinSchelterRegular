#!/bin/bash
# geom_test.sh name...  (m2box, ~/scratch/classify): geometric-irreducibility evidence for stage-C components
cd ~/scratch/classify; mkdir -p geom_test
for n in "$@"; do
  awk '/^load /{next} {print} /^Gens :=/{exit}' stageC/$n.m > geom_test/$n.m; cat geom_test_tail.m >> geom_test/$n.m
  ( cd geom_test && timeout 3600 magma -b $n.m < /dev/null > $n.out 2>&1; grep -E "^GEOM|rror" $n.out | head -8 ) &
done; wait
