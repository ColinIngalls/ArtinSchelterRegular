#!/bin/bash
# import_loop.sh (on m2box, detached, in ~/scratch/classify/m2B/cluster): every 5 min, Magma-import each
# primes/J.METH.primes that has no stageB/J.cl_METH.log yet (one at a time, 2 h limit), then install it
# as stageB/J.log unless J is already installed (stageB/J.log has STRATUM .. DONE) or a Magma B job for J
# is still running (status.txt). Log: import_loop.log. touch STOP_IMPORT to end.
cd ~/scratch/classify/m2B/cluster; C=~/scratch/classify; LOG=import_loop.log
log() { echo "$(date '+%m-%d %H:%M:%S') $*" >> $LOG; }
log start
while [ ! -f STOP_IMPORT ]; do
  for p in primes/*.primes; do
    [ -e "$p" ] || continue
    b=$(basename $p .primes); J=${b%.*}; M=${b##*.}; L=$C/stageB/$J.cl_$M.log
    if [ ! -s $L ]; then
      [ -s tmp/$J.hdr ] || { log "$J: no header"; continue; }
      log "import $J $M"; out=$(./import_primes.sh $J $M 2>&1 | tr '\n' ' '); log "  $out"
    fi
    grep -q '^STRATUM .* DONE' $L 2>/dev/null || continue
    grep -q '^STRATUM .* DONE' $C/stageB/$J.log 2>/dev/null && continue        # already installed
    if grep -q "B/$J  " $C/status.txt; then continue; fi                         # Magma job still running
    [ -f $C/stageB/$J.log ] && [ ! -f $C/stageB/$J.magma_timeout.log ] && mv $C/stageB/$J.log $C/stageB/$J.magma_timeout.log
    cp $L $C/stageB/$J.log; log "installed $J from $M: $(grep '^COMBO' $L)"
    log "  collect_B: $(cd $C && python3 collect_B.py | head -1)"
  done
  sleep 300
done
log stop
