#!/bin/bash
# poll pc211 every 2 min; install each finished eta0 combo on m2box (install_eta0.sh refuses
# combos whose Magma B job is still running); stop when every combo is installed or failed.
cd "$(dirname "$0")/.."
LIST="st080_c2211 st112_c411 st091_c2211 st114_c222 st114_c411 st121_c411 st124_c222 st124_c411 st124_c600 st125_c33"
touch work/eta0_installed.txt
while true; do
  left=0
  for J in $LIST; do
    grep -qx $J work/eta0_installed.txt && continue
    R=$(timeout 30 ssh pc211 "cat ~/as-regular-project/classify/m2B/work/$J.eta0.run 2>/dev/null")
    if echo "$R" | grep -q '^STRATUM .* DONE'; then
      out=$(timeout 300 ./install_eta0.sh $J 2>&1); echo "$(date '+%m-%d %H:%M') $out"
      echo "$out" | grep -q installed && echo $J >> work/eta0_installed.txt || left=$((left+1))
    elif echo "$R" | grep -q -E 'failed|rror'; then echo "$(date '+%m-%d %H:%M') $J FAILED: $R"; echo $J >> work/eta0_installed.txt
    else left=$((left+1)); fi
  done
  [ $left -eq 0 ] && { echo "all done"; exit 0; }
  sleep 120
done
