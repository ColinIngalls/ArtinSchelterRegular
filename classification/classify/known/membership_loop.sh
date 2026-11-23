#!/bin/bash
# membership_loop.sh (m2box, detached: cd ~/scratch/classify && setsid nohup known/membership_loop.sh &): every 30 min
# rerun the known-algebra membership for finished strata whose candidates changed (membership_auto.py).
# Log: known/membership_loop.log.  touch STOP_MEMBERSHIP to end.
cd ~/scratch/classify
while [ ! -f STOP_MEMBERSHIP ]; do
  echo "$(date '+%m-%d %H:%M:%S') $(python3 known/membership_auto.py 2>&1 | tail -1)" >> known/membership_loop.log
  sleep 1800
done
echo "$(date '+%m-%d %H:%M:%S') stop" >> known/membership_loop.log
