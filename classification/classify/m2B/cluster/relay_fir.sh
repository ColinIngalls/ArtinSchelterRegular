#!/bin/bash
# relay_fir.sh (pc211, detached): every 5 min, using pc211's fir ControlMaster (needs one interactive
# `ssh fir` with Duo from pc211, e.g. `ssh -t pc211 ssh fir` from the laptop):
#   submit step 2 on fir for new step-1 results, copy final primes fir -> pc211 -> m2box (cluster/final/,
#   where m2box's import_loop3.sh installs them). If the fir connection is gone: touch NEED_FIR_LOGIN
#   and retry later (never prompts). Log: relay.log.  touch STOP_RELAY to end.
cd "$(dirname "$0")"; mkdir -p final primes
log() { echo "$(date '+%m-%d %H:%M') $*" >> relay.log; }
log start
while [ ! -f STOP_RELAY ]; do
  if ssh -O check fir 2>/dev/null && timeout 60 ssh -o BatchMode=yes fir true 2>/dev/null; then
    rm -f NEED_FIR_LOGIN
    s=$(timeout 300 ssh -o BatchMode=yes fir 'bash ~/scratch/asreg/submit_step2_pending.sh' 2>&1 | grep -E "step2:" )
    timeout 600 rsync -az -e "ssh -o BatchMode=yes" --include='*.primes' --exclude='*' fir:scratch/asreg/out/ primes/
    mv -f primes/*.final.primes final/ 2>/dev/null
    timeout 600 rsync -az final/ m2box:scratch/classify/m2B/cluster/final/
    q=$(timeout 60 ssh -o BatchMode=yes fir 'squeue -h -u $USER | wc -l')
    log "ok: $(ls final | wc -l) final, $(ls primes | wc -l) step-1, $q fir jobs queued/running ${s}"
  else
    [ -f NEED_FIR_LOGIN ] || log "fir connection gone: log in with  ssh -t pc211 ssh fir"
    touch NEED_FIR_LOGIN
  fi
  sleep 300
done
log stop
