#!/bin/bash
# watch_side.sh : runs on pc211 next to rank3_batch.sh (every 5 min).
# - side combos (work/batch_side.txt, M2 result in m2box stageB/J.m2b.log): once the scheduler has
#   recorded B/J as 'timeout' in state.jsonl and the M2 import has a COMBO line, move the Magma
#   log to J.magma_timeout.log and the M2 log to J.log. If Magma finished on its own ('done'),
#   keep Magma's log.
# - main combos (run_m2b writes stageB/J.log directly): nothing to swap.
# - after any change: python3 collect_B.py on m2box (the scheduler then runs the new stage-C jobs).
# Exits when rank3_batch.sh has ended and every combo is resolved. Log: work/watch_side.log
cd "$(dirname "$0")"
SINCE="2026-09-30"; LOG=work/watch_side.log; DONE=work/watch_side.done; touch $DONE
say() { echo "$(date '+%m-%d %H:%M:%S') $*" >> $LOG; }
say "start"
while true; do
    changed=0
    for J in $(cat work/batch_main.txt); do
        grep -qx "$J" $DONE && continue
        if grep -q '^COMBO' work/$J.run 2>/dev/null; then echo $J >> $DONE; changed=1; say "$J: main combo finished"
        elif grep -qE 'failed' work/$J.run 2>/dev/null; then echo $J >> $DONE; say "$J: M2 FAILED: $(head -3 work/$J.run | tr '\n' ' ')"; fi
    done
    for J in $(cat work/batch_side.txt); do
        grep -qx "$J" $DONE && continue
        if grep -qE 'failed' work/$J.run 2>/dev/null; then echo $J >> $DONE; say "$J: M2 FAILED (Magma log left alone): $(head -3 work/$J.run | tr '\n' ' ')"; continue; fi
        grep -q '^COMBO' work/$J.run 2>/dev/null || continue          # M2 side result not ready yet
        # only records of the current 24h run (started 09-29 19:58); older 2h timeouts from 09-27 exist
        st=$(ssh m2box "cd ~/scratch/classify && grep '\"job\": \"B/$J\"' state.jsonl | tail -1" | awk -v s="$SINCE" -F'"at": "' '$2 >= s' | sed -n 's/.*"status": "\([a-z]*\)".*/\1/p')
        case "$st" in
            timeout)
                out=$(ssh m2box "cd ~/scratch/classify/stageB && grep -q '^COMBO' $J.m2b.log && mv $J.log $J.magma_timeout.log && mv $J.m2b.log $J.log && echo swapped" 2>&1)
                if [ "$out" = swapped ]; then echo $J >> $DONE; changed=1; say "$J: Magma timed out -> M2 log swapped in"
                else say "$J: swap FAILED: $out"; fi ;;
            done)
                echo $J >> $DONE; changed=1; say "$J: Magma finished on its own -> kept Magma log (M2 log stays as $J.m2b.log)" ;;
            *) ;;                                                      # Magma still running
        esac
    done
    if ! pgrep -f rank3_batch.sh > /dev/null; then                     # batch over: give up on combos without a result
        for J in $(cat work/batch_main.txt work/batch_side.txt); do
            grep -qx "$J" $DONE && continue
            grep -q '^COMBO' work/$J.run 2>/dev/null && continue       # side combo waiting for the Magma timeout
            echo $J >> $DONE; say "$J: batch ended with no COMBO line (import timeout?): $(tail -2 work/$J.run 2>/dev/null | tr '\n' ' ')"
        done
    fi
    if [ $changed = 1 ]; then
        say "collect_B: $(ssh m2box 'cd ~/scratch/classify && python3 collect_B.py 2>&1 | tail -3' | tr '\n' ' ')"
    fi
    n=$(cat work/batch_main.txt work/batch_side.txt | grep -cvxFf $DONE)
    if [ "$n" = 0 ] && ! pgrep -f rank3_batch.sh > /dev/null; then say "all combos resolved, exiting"; exit 0; fi
    sleep 300
done
