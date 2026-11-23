#!/bin/bash
# post_interp.sh (pc211, detached): for every certified interp/J.METH.primes without a final yet:
# M2 step 2 -> interp/J.METH.final.primes -> m2box cluster/final/ (import_loop3 imports and installs).
cd ~/as-regular-project/classify/m2B/cluster; LOG=interp/post.log
while true; do
  for f in interp/st*_c*.svar.primes interp/st*_c*.eta0.primes; do
    [ -e "$f" ] || continue
    grep -q "CERTIFIED" "$f" || continue
    b=$(basename $f .primes); J=${b%.*}; M=${b##*.}; F=interp/$J.$M.final.primes
    [ -s $F ] && continue
    S=$([ "$M" = eta0 ] && echo 1 || echo "")
    echo "$(date +%m-%d_%H:%M) step2 $J $M" >> $LOG
    M2 --script m2b_step2.m2 mats/$J.mat $f $F $S > /dev/null 2>> $LOG
    if grep -q '^DONE' $F 2>/dev/null; then
      scp -q $F m2box:scratch/classify/m2B/cluster/final/$J.$M.final.primes && echo "$(date +%m-%d_%H:%M) sent $J $M: $(tail -1 $F)" >> $LOG
    else echo "$(date +%m-%d_%H:%M) step2 FAILED $J $M" >> $LOG; fi
  done
  grep -q "ALL DONE" interp/interp.log 2>/dev/null && [ -z "$(for f in interp/st*_c*.primes; do grep -q CERTIFIED $f && b=$(basename $f .primes) && [ ! -s interp/$b.final.primes ] && echo x; done)" ] && break
  sleep 120
done
echo "$(date +%m-%d_%H:%M) post done" >> $LOG
