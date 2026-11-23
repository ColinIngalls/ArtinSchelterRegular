#!/bin/bash
# sync_results2.sh (laptop, needs the fir ControlMaster): submit step 2 for new step-1 results on fir,
# then copy the final primes fir -> laptop -> m2box (cluster/final/).
cd "$(dirname "$0")"; mkdir -p final
ssh fir 'bash ~/scratch/asreg/submit_step2_pending.sh'
rsync -az --include='*.final.primes' --exclude='*' fir:scratch/asreg/out/ final/
rsync -az final/ m2box:scratch/classify/m2B/cluster/final/
ls final | wc -l
