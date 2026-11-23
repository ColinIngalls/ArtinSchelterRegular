#!/bin/bash
# Slurm array task: line $SLURM_ARRAY_TASK_ID of $TASKS = "<job> <method>": M2 step 2 (two-generator
# minors per step-1 prime) -> out/<job>.<method>.final.primes
cd "$SLURM_SUBMIT_DIR"
read J METH < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $TASKS)
X=; [ "$METH" = eta0 ] && X=1
module load apptainer
SIF=${SIF:-$HOME/scratch/asreg/m2_noble.sif}
apptainer exec --bind $PWD $SIF M2 --script m2b_step2.m2 mats/$J.mat out/$J.$METH.primes out/$J.$METH.final.part $X > out/$J.$METH.step2.log 2>&1
grep -q '^DONE' out/$J.$METH.final.part && mv out/$J.$METH.final.part out/$J.$METH.final.primes
rm -f out/$J.$METH.step2.queued
echo "$J $METH: $(tail -1 out/$J.$METH.final.primes 2>/dev/null)"
grep -q '^DONE' out/$J.$METH.final.primes 2>/dev/null || exit 1
