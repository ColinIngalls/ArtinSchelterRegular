#!/bin/bash
# run_split.sh LIST P TIMEOUT: exact split decomposition (m2b_split.m2) per combo -> split/J.METH.primes
# m = 0 (no s): METH svar ("-"); m = 1: eta0 with S0 = 1.
cd ~/as-regular-project/classify/m2B/cluster; mkdir -p split
L=$1; P=${2:-4}; T=${3:-86400}
one() {
  J=$1; T=$2
  read _ m nc N < <(head -1 mats/$J.mat)
  if [ "$m" = 0 ]; then S=-; M=svar; else S=1; M=eta0; fi
  echo "$(date +%m-%d_%H:%M) start $J $M" >> split/split.log
  ( ulimit -v 60000000; /usr/bin/time -v timeout $T M2 --script m2b_split.m2 mats/$J.mat split/$J.$M.primes $S 0 full ) > split/$J.out 2> split/$J.err
  echo "$(date +%m-%d_%H:%M) end $J rc=$? $(tail -1 split/$J.$M.primes 2>/dev/null) $(grep -E 'Maximum resident' split/$J.err | tr -s ' ')" >> split/split.log
}
export -f one
xargs -a $L -P $P -I{} bash -c "one {} $T"
echo "$(date +%m-%d_%H:%M) ALL DONE" >> split/split.log
