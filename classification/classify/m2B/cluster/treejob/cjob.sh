#!/bin/bash
# cjob.sh SCRIPT ARGS... : run "bash SCRIPT ARGS" inside the M2 container from ~/scratch/asreg/tree (rorqual/nibi).
#   sbatch --account=def-cingalls-ab --cpus-per-task=C --mem=M --time=T --job-name=X --output=slurm/%x-%j.out cjob.sh S ...
cd "$SLURM_SUBMIT_DIR"
module load apptainer 2>/dev/null || module load apptainer/1.4.5
BASE=$(cd ..; pwd -P); SIF=${SIF:-$BASE/m2_noble.sif}
echo "$(date) host $(hostname) $* cpus $SLURM_CPUS_PER_TASK mem $SLURM_MEM_PER_NODE"
apptainer exec --bind $BASE $SIF bash "$@"
echo "$(date) rc $?"
