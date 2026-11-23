#!/bin/bash
# run_interp.sh LIST P: exact interpolation decomposition (m2b_interp.m2) per combo -> interp/J.METH.primes
cd ~/as-regular-project/classify/m2B/cluster; mkdir -p interp
L=$1; P=${2:-7}
one() {
  J=$1
  read _ m nc N < <(head -1 mats/$J.mat)
  if [ "$m" = 0 ]; then S=-; M=svar; else S=1; M=eta0; fi
  echo "$(date +%m-%d_%H:%M) start $J $M" >> interp/interp.log
  /usr/bin/time -v M2 --script m2b_interp.m2 mats/$J.mat interp/$J.$M.primes $S > interp/$J.out 2> interp/$J.err
  echo "$(date +%m-%d_%H:%M) end $J $(tail -1 interp/$J.$M.primes 2>/dev/null) $(grep -E 'rror' interp/$J.err | head -1)" >> interp/interp.log
}
export -f one
xargs -a $L -P $P -I{} bash -c "one {}"
echo "$(date +%m-%d_%H:%M) ALL DONE" >> interp/interp.log
