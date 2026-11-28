#!/bin/bash
# rerun_stageR_roc.sh LIST : rerun stage-R jobs with RunOnCertified := true (as the shipped logs were made,
# make_stageR.py extra argument), same seed as the shipped log, into ~/scratch/rerun1123/out_roc/.
R=$HOME/scratch/rerun1123; C=$HOME/scratch/classify
mkdir -p $R/roc/stageR $R/out_roc/stageR
while read rel; do
  seed=$(awk -F'\t' -v r="$rel" '$3==r{print $4}' $R/jobs.tsv)
  { echo 'RunOnCertified := true;'; cat "$C/$rel"; } > "$R/roc/$rel"
  ( cd $R/lib && nice -n 5 timeout 1800 magma -S $seed "$R/roc/$rel" < /dev/null > "$R/out_roc/${rel%.m}.log" 2>&1 )
  echo "$rel $? $seed"
done < "$1"
echo ROC_DONE
