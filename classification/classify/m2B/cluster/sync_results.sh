#!/bin/bash
# sync_results.sh (on the laptop, needs the fir ControlMaster): finished primes fir -> laptop -> m2box.
cd "$(dirname "$0")"; mkdir -p primes
rsync -az --include='*.primes' --exclude='*' fir:scratch/asreg/out/ primes/
rsync -az primes/ m2box:scratch/classify/m2B/cluster/primes/
ls primes | wc -l
