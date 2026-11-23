#!/bin/bash
# submit.sh <tasksfile> <cpus> <mem> <time> [name]   e.g. ./submit.sh tasks_small.txt 4 32G 24:00:00 small
T=$1; C=$2; MEM=$3; TIME=$4; NAME=${5:-m2b}
n=$(grep -c . $T)
sbatch --account=${ACCOUNT:-def-cingalls-ab} --array=1-$n --cpus-per-task=$C --mem=$MEM --time=$TIME \
  --job-name=$NAME --output=slurm/%x-%A_%a.out --export=ALL,TASKS=$T ${RUNTASK:-run_task2.sh}
