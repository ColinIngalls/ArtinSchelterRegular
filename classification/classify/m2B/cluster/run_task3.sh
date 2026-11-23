#!/bin/bash
# Slurm array task: line $SLURM_ARRAY_TASK_ID of $TASKS = "<job> <method>", method svar | eta0.
# Runs Macaulay2 minimalPrimes on gens/<job>.gens (or, if absent, mats/<job>.mat via m2b_primes_mat.m2) -> out/<job>.<method>.primes (+ .log, .time)
cd "$SLURM_SUBMIT_DIR"
TASKS=${TASKS:-tasks.txt}
read J METH < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $TASKS)
[ -n "$J" ] || { echo "no task $SLURM_ARRAY_TASK_ID"; exit 1; }
mkdir -p out
[ -s out/$J.$METH.primes ] && grep -q '^DONE' out/$J.$METH.primes && { echo "$J $METH already done"; exit 0; }
SCRIPT=m2b_primes.m2; [ "$METH" = eta0 ] && SCRIPT=m2b_primes_eta0.m2
IN=gens/$J.gens; EXTRA=
if [ ! -s $IN ]; then IN=mats/$J.mat; SCRIPT=m2b_primes_mat.m2; [ "$METH" = eta0 ] && EXTRA=1; fi   # minors built in M2
module load apptainer
SIF=${SIF:-$HOME/scratch/asreg/m2_noble.sif}
M2="apptainer exec --bind $PWD $SIF M2"
echo "$(date) host $(hostname) task $SLURM_ARRAY_TASK_ID: $J $METH cpus $SLURM_CPUS_PER_TASK mem $SLURM_MEM_PER_NODE"
/usr/bin/time -v -o out/$J.$METH.time $M2 --script $SCRIPT $IN out/$J.$METH.primes.part $EXTRA > out/$J.$METH.log 2>&1
rc=$?
grep -q '^DONE' out/$J.$METH.primes.part 2>/dev/null && mv out/$J.$METH.primes.part out/$J.$METH.primes
echo "$(date) rc $rc $(tail -1 out/$J.$METH.primes 2>/dev/null)"
grep -E "Elapsed|Maximum resident" out/$J.$METH.time
grep -q "^DONE" out/$J.$METH.primes 2>/dev/null || exit 1
