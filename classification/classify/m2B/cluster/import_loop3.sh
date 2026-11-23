#!/bin/bash
# import_loop3.sh (on m2box, detached, in ~/scratch/classify/m2B/cluster): like import_loop2.sh but for STEP-2 (final) primes final/<J>.<M>.final.primes; runs
# up to $IMPORT_P (default 4) Magma imports at once (lock files tmp/<J>.<M>.importfin), checks every 2 min.
# Install rule: first finished result for a combo wins; never overwrite an installed (STRATUM DONE) log;
# wait while a Magma B job for the combo is running (status.txt). Log: import_loop.log. touch STOP_IMPORT to end.
cd ~/scratch/classify/m2B/cluster; C=~/scratch/classify; LOG=import_loop.log; P=${IMPORT_P:-4}
log() { echo "$(date '+%m-%d %H:%M:%S') $*" >> $LOG; }
log "start (loop3, final primes, $P parallel)"
while [ ! -f STOP_IMPORT ]; do
  for p in final/*.final.primes; do
    [ -e "$p" ] || continue
    b=$(basename $p .final.primes); J=${b%.*}; M=${b##*.}; L=$C/stageB/$J.fin_$M.log; K=tmp/$J.$M.importfin
    if [ ! -s $L ] && [ ! -e $K ]; then
      [ -s tmp/$J.hdr ] || continue
      [ $(ls tmp/*.importfin 2>/dev/null | wc -l) -ge $P ] && continue
      touch $K; log "import $J $M"
      ( out=$(./import_final.sh $J $M 2>&1 | tr '\n' ' '); log "  $J $M: $out"; rm -f $K ) &
      continue
    fi
    [ -e $K ] && continue
    grep -q '^STRATUM .* DONE' $L 2>/dev/null || continue
    grep -q '^STRATUM .* DONE' $C/stageB/$J.log 2>/dev/null && continue
    grep -q "B/$J  " $C/status.txt && continue
    [ -f $C/stageB/$J.log ] && [ ! -f $C/stageB/$J.magma_timeout.log ] && mv $C/stageB/$J.log $C/stageB/$J.magma_timeout.log
    cp $L $C/stageB/$J.log; log "installed $J from $M: $(grep '^COMBO' $L)"
    log "  collect_B: $(cd $C && python3 collect_B.py | head -1)"
  done
  sleep 120
done
log stop
