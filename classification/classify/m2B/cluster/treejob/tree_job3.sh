#!/bin/bash
# Slurm array task: line $SLURM_ARRAY_TASK_ID of $TASKS = "J POOL TIMEOUT NPRIMES MAXDEPTH TORUS_MULT";
# runs ${RUNNER:-run_tree_cluster.sh} in the M2 container (cwd ~/scratch/asreg/tree).
#   sbatch --account=def-cingalls-ab --array=1-K --cpus-per-task=C --mem=M --time=T --job-name=tree \
#          --output=slurm/%x-%A_%a.out --export=ALL,TASKS=tasks_tree.txt tree_job.sh
cd "$SLURM_SUBMIT_DIR"
mkdir -p ../out
read J POOL TO NP MD TM < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $TASKS)
[ -n "$J" ] || { echo "no task $SLURM_ARRAY_TASK_ID"; exit 1; }
module load apptainer 2>/dev/null || module load apptainer/1.4.5
BASE=$(cd ..; pwd -P)                          # .../asreg (scratch path differs per cluster)
SIF=${SIF:-$BASE/m2_noble.sif}
echo "$(date) host $(hostname) task $SLURM_ARRAY_TASK_ID: $J pool $POOL T $TO np $NP md $MD tm $TM cpus $SLURM_CPUS_PER_TASK mem $SLURM_MEM_PER_NODE"
TORUS_MULT=$TM apptainer exec --bind $BASE $SIF bash ${RUNNER:-run_tree_cluster.sh} $J $POOL $TO $NP $MD
echo "$(date) rc $?"; tail -3 trees1/$J/run.log
