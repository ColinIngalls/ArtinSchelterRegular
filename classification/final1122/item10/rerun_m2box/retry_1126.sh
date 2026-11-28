#!/bin/bash
# retry_1126.sh: rerun (same seed, no other load) the two originally-finished jobs that did not reproduce on 11-23:
#   hopf st117_222_2.s1.gl (TIMEOUT at the 12 h cap under load 22; original 5.3 h) and
#   item3 st095_2211_9.ob2.s1 (segfault at 391 s in the 11-23 rerun). Logs -> out_retry/, summary retry.log.
R=$HOME/scratch/rerun1123; C=$HOME/scratch/classify
for rel in final1122/item3/genjobs/st095_2211_9.ob2.s1.m final1122/hopf/jobs/st117_222_2.s1.gl.m; do
  seed=$(awk -F'\t' -v r="$rel" '$3==r{print $4}' $R/jobs.tsv)
  out=$R/out_retry/${rel%.m}.log; mkdir -p "$(dirname "$out")"
  t0=$(date +%s)
  ( cd $R/lib && timeout 86400 magma -S $seed "$C/$rel" < /dev/null > "$out" 2>&1 ); rc=$?
  echo "$rel rc=$rc seed=$seed elapsed=$(( $(date +%s) - t0 ))s segv=$(grep -c 'Segmentation fault' "$out")" >> $R/retry.log
done
echo RETRY_DONE $(date) >> $R/retry.log
