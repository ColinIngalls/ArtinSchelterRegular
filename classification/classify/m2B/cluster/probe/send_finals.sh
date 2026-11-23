#!/bin/bash
# send_finals.sh (pc211, detached): copy every certified FINAL interp result to m2box cluster/final/
cd ~/as-regular-project/classify/m2B/cluster; LOG=interp/send.log; touch interp/sent.txt
while true; do
  for F in interp/st*_c*.svar.final.primes interp/st*_c*.eta0.final.primes; do
    [ -e "$F" ] || continue
    grep -q "CERTIFIED FINAL" "$F" || continue
    grep -qx "$F" interp/sent.txt && continue
    b=$(basename $F .final.primes)
    scp -q $F m2box:scratch/classify/m2B/cluster/final/$b.final.primes && echo "$F" >> interp/sent.txt && echo "$(date +%m-%d_%H:%M) sent $b: $(tail -1 $F)" >> $LOG
  done
  [ -f interp/STOP_SEND ] && break
  sleep 60
done
