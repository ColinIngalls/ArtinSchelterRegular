#!/bin/bash
# cjob2.sh SCRIPT ARGS... : cjob.sh + robustness against "squashfuse_ll failed to mount ... in 10s" (seen on rorqual
# rc nodes 10-12): the SIF is copied to node-local $SLURM_TMPDIR and the container start is retried up to 5 times.
cd "$SLURM_SUBMIT_DIR"
module load apptainer 2>/dev/null || module load apptainer/1.4.5
BASE=$(cd ..; pwd -P); SIF=${SIF:-$BASE/m2_noble.sif}
if [ -n "$SLURM_TMPDIR" ] && cp $SIF $SLURM_TMPDIR/m2.sif 2>/dev/null; then SIF=$SLURM_TMPDIR/m2.sif; fi
echo "$(date) host $(hostname) $* cpus $SLURM_CPUS_PER_TASK mem $SLURM_MEM_PER_NODE sif $SIF"
for try in 1 2 3 4 5; do
  apptainer exec --bind $BASE $SIF true 2>/dev/null && break
  echo "$(date) container start failed (try $try)"; sleep 30
done
apptainer exec --bind $BASE $SIF bash "$@"
echo "$(date) rc $?"
