#!/bin/bash
# m2queue.sh: one-machine queue for M2 stage-B jobs (run detached on pc211:
#   cd ~/as-regular-project/classify/m2B && setsid nohup ./m2queue.sh > work/m2queue.out 2>&1 < /dev/null &)
# work/queue.txt      lines "<type> <job>", type = m2b (run_m2b.sh, s as a variable / rank 4)
#                     or eta0 (run_m2b_eta0.sh, torsion point); appendable while running; '#' = comment
# work/queue.slots    max number of queue jobs before the end of their M2 phase (default 1: M2 multithreads;
#                     a job whose M2 is done but whose Magma import on m2box still runs frees its slot)
# work/queue.minfree  start a job only if MemAvailable >= this many GB (default 20)
# work/queue.maxh     kill a job's M2 after this many hours (default 72)
# work/queue.log      events;  work/queue.state  "<job> <status> <secs>" per finished job
# work/install_pending.txt  eta0 jobs whose log still has to be installed on m2box
#                     (install_eta0.sh refuses while a Magma B job for the combo is running; retried)
# After every finished job: eta0 -> install_eta0.sh, m2b -> collect_B.py on m2box.
# touch work/STOP to stop starting new jobs (running ones continue; the runner exits when idle).
cd "$(dirname "$0")"
W=work; Q=$W/queue.txt; ST=$W/queue.state; LOG=$W/queue.log
touch $Q $ST $W/install_pending.txt
declare -A PID TYPE T0
log() { echo "$(date '+%m-%d %H:%M:%S') $*" >> $LOG; }
val() { [ -s $W/$1 ] && cat $W/$1 || echo $2; }
in_m2() { pgrep -u $USER -f "M2-binary.*work/$1\.gens" > /dev/null; }
primes() { [ ${TYPE[$1]} = eta0 ] && echo $W/$1.eta0.primes || echo $W/$1.primes; }
occupies() { ! grep -q '^DONE' $(primes $1) 2>/dev/null; }   # gens step or M2 still running
memfree() { awk '/MemAvailable/ {print int($2/1048576)}' /proc/meminfo; }
next_job() {   # first line of the queue not started yet
    grep -v '^#' $Q | awk 'NF==2' | while read t j; do
        grep -q "^$j " $ST && continue; [ -n "${PID[$j]}" ] && continue
        echo "$t $j"; break
    done
}
try_installs() {
    for j in $(cat $W/install_pending.txt); do
        grep -q '^STRATUM .* DONE' $W/$j.eta0.run 2>/dev/null || continue
        out=$(timeout 600 ./install_eta0.sh $j 2>&1 | tr '\n' ' ')
        if echo "$out" | grep -q installed; then
            log "installed $j: $out"; grep -vx $j $W/install_pending.txt > $W/install_pending.tmp; mv $W/install_pending.tmp $W/install_pending.txt
        fi
    done
}
log "start (slots $(val queue.slots 1), minfree $(val queue.minfree 20) GB)"
last_inst=0
while true; do
    # finished jobs
    for j in "${!PID[@]}"; do
        if ! kill -0 ${PID[$j]} 2>/dev/null; then
            secs=$(( $(date +%s) - ${T0[$j]} ))
            if [ ${TYPE[$j]} = eta0 ]; then R=$W/$j.eta0.run; else R=$W/$j.run; fi
            if grep -q '^STRATUM .* DONE' $R 2>/dev/null; then status=DONE; else status=FAILED; fi
            echo "$j $status $secs" >> $ST; log "finished $j: $status (${secs}s) $(grep -E '^(COMBO|.*M2)' $R | tr '\n' ' ')"
            if [ ${TYPE[$j]} = eta0 ]; then
                [ $status = DONE ] && { grep -qx $j $W/install_pending.txt || echo $j >> $W/install_pending.txt; }
            elif [ $status = DONE ]; then
                log "collect_B: $(timeout 600 ssh m2box 'cd ~/scratch/classify && python3 collect_B.py' 2>&1 | head -1)"
            fi
            unset PID[$j] TYPE[$j] T0[$j]
        fi
    done
    # overlong jobs
    maxs=$(( $(val queue.maxh 72) * 3600 ))
    for j in "${!PID[@]}"; do
        if [ $(( $(date +%s) - ${T0[$j]} )) -gt $maxs ] && in_m2 $j; then
            log "timeout $j: killing its M2"; pkill -u $USER -f "M2-binary.*work/$j\.gens"
        fi
    done
    # installs (every 5 min)
    if [ $(( $(date +%s) - last_inst )) -ge 300 ]; then try_installs; last_inst=$(date +%s); fi
    # start new jobs
    if [ ! -f $W/STOP ]; then
        n=0; for j in "${!PID[@]}"; do occupies $j && n=$((n+1)); done
        if [ $n -lt $(val queue.slots 1) ] && [ $(memfree) -ge $(val queue.minfree 20) ]; then
            nj=$(next_job)
            if [ -n "$nj" ]; then
                set -- $nj; t=$1; j=$2
                if [ $t = eta0 ]; then rm -f $W/$j.eta0.primes; else rm -f $W/$j.primes; fi
                if [ $t = eta0 ]; then ./run_m2b_eta0.sh $j > $W/$j.eta0.run 2>&1 &
                else ./run_m2b.sh $j > $W/$j.run 2>&1 & fi
                PID[$j]=$!; TYPE[$j]=$t; T0[$j]=$(date +%s)
                log "start $t $j (pid ${PID[$j]}, MemAvailable $(memfree) GB)"
                continue
            fi
        fi
    fi
    if [ ${#PID[@]} -eq 0 ] && [ -z "$(next_job)" ] && { [ -f $W/STOP ] || [ ! -s $W/install_pending.txt ]; }; then
        [ -f $W/STOP ] && { log "STOP and idle: exit"; exit 0; }
    fi
    sleep 60
done
