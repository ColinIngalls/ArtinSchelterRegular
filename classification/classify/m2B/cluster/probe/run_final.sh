#!/bin/bash
# run_final.sh LIST P: m2b_interp4.m2 in final mode -> interp/J.METH.final.primes
cd ~/as-regular-project/classify/m2B/cluster
L=$1; P=${2:-6}
one() {
  J=$1
  read _ m nc N < <(head -1 mats/$J.mat)
  if [ "$m" = 0 ]; then S=-; M=svar; else S=1; M=eta0; fi
  echo "$(date +%m-%d_%H:%M) start FINAL $J $M" >> interp/interp.log
  /usr/bin/time -v M2 --script m2b_interp4.m2 mats/$J.mat interp/$J.$M.final.primes $S 8 final > interp/$J.fout 2> interp/$J.ferr
  echo "$(date +%m-%d_%H:%M) end FINAL $J $(tail -1 interp/$J.$M.final.primes 2>/dev/null) $(grep -E 'rror' interp/$J.ferr | head -1)" >> interp/interp.log
}
export -f one
xargs -a $L -P $P -I{} bash -c "one {}"
echo "$(date +%m-%d_%H:%M) FINAL ALL DONE" >> interp/interp.log
