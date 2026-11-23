#!/bin/bash
# relay_cluster.sh HOST (pc211, detached): like relay_fir.sh for another Alliance cluster (e.g. nibi).
# Every 5 min, using pc211's HOST ControlMaster (needs one interactive `ssh -t pc211 ssh HOST` with Duo):
#   submit step 2 on HOST for new step-1 results, copy final primes HOST -> pc211 -> m2box (cluster/final/,
#   where m2box's import_loop3.sh installs them; first finished result per combo wins, fir or HOST).
#   If the connection is gone: touch NEED_<HOST>_LOGIN and retry later. Log: relay_HOST.log.
#   touch STOP_RELAY_HOST to end.
H=${1:?usage: relay_cluster.sh HOST}
cd "$(dirname "$0")"; mkdir -p final primes_$H
log() { echo "$(date '+%m-%d %H:%M') $*" >> relay_$H.log; }
log start
while [ ! -f STOP_RELAY_$H ]; do
  if ssh -O check $H 2>/dev/null && timeout 60 ssh -o BatchMode=yes $H true 2>/dev/null; then
    rm -f NEED_${H}_LOGIN
    s=$(timeout 300 ssh -o BatchMode=yes $H 'bash -lc "bash ~/scratch/asreg/submit_step2_pending.sh"' 2>&1 | grep -E "step2:" )
    timeout 600 rsync -az -e "ssh -o BatchMode=yes" --include='*.primes' --exclude='*' $H:scratch/asreg/out/ primes_$H/
    for f in primes_$H/*.final.primes; do [ -e "$f" ] && { [ -e final/$(basename $f) ] || cp $f final/; }; done
    timeout 600 rsync -az final/ m2box:scratch/classify/m2B/cluster/final/
    q=$(timeout 60 ssh -o BatchMode=yes $H 'squeue -h -u $USER | wc -l')
    log "ok: $(ls primes_$H/*.final.primes 2>/dev/null | wc -l) final from $H, $(ls primes_$H | wc -l) files, $q $H jobs queued/running ${s}"
  else
    [ -f NEED_${H}_LOGIN ] || log "$H connection gone: log in with  ssh -t pc211 ssh $H"
    touch NEED_${H}_LOGIN
  fi
  sleep 300
done
log stop
