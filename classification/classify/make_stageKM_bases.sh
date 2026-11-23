#!/bin/bash
# make_stageKM_bases.sh J [KMDEG=11] (on m2box, ~/scratch/classify): stage KM jobs stageKM/J.b<i>-<j>_<a>.m with the
# elementary basis change x_i = y_i + a y_j (KMM), all i != j, a in {1, -1, 2}; prints their names for a run list.
J=$1; G=${2:-11}; cd ~/scratch/classify
for i in 1 2 3 4; do for j in 1 2 3 4; do [ $i = $j ] && continue; for a in 1 -1 2; do
  M=$(python3 -c "print([[ (1 if r==c else 0) + ($a if (r,c)==($i,$j) else 0) for c in range(1,5)] for r in range(1,5)])")
  ./make_stageKM.sh $J 1 $G > /dev/null
  t=stageKM/$J.b$i-${j}_$a.m
  sed "s/^KMSEED := 1; KMDEG := $G;/KMSEED := 1; KMDEG := $G; KMM := $M;/" stageKM/$J.s1.m > $t
  echo ../stageKM/$J.b$i-${j}_$a
done; done; done
