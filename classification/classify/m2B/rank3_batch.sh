#!/bin/bash
# the open rank-3 combos (st112/st114 are still running under the scheduler -> side logs)
cd "$(dirname "$0")"
for J in st080_c2211 st090_c2211 st091_c2211 st099_c222 st121_c411 st124_c222 st124_c411 st124_c600 st125_c33; do echo $J; done > work/batch_main.txt
for J in st112_c222 st112_c411 st114_c222 st114_c411; do echo $J; done > work/batch_side.txt
# runs on pc211 (office desktop, 12 cores): main list 4 at a time, side list 2 at a time, concurrently
xargs -P 4 -I{} sh -c './run_m2b.sh {} > work/{}.run 2>&1' < work/batch_main.txt &
xargs -P 2 -I{} sh -c './run_m2b.sh {} {}.m2b.log > work/{}.run 2>&1' < work/batch_side.txt &
wait
