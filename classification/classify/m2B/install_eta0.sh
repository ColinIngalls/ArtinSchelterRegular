#!/bin/bash
# install_eta0.sh stNNN_cK [eta0log]: on m2box, make the torsion-point log the stage-B log of the combo
# (old log kept as .magma_timeout.log unless one exists already), then rerun collect_B.py.
# Refuses if a Magma stage-B job for the combo is still running (kill it by PID first).
J=$1; SRC=${2:-$J.eta0.log}
ssh m2box "cd ~/scratch/classify && grep -q '^STRATUM .* DONE' stageB/$SRC || { echo '$J: $SRC not finished'; exit 1; }
  if grep -q 'B/$J  ' status.txt; then echo '$J: Magma job still running (status.txt)'; exit 1; fi
  [ -f stageB/$J.log ] && [ ! -f stageB/$J.magma_timeout.log ] && mv stageB/$J.log stageB/$J.magma_timeout.log
  cp stageB/$SRC stageB/$J.log && echo '$J: installed' && python3 collect_B.py | tail -2"
