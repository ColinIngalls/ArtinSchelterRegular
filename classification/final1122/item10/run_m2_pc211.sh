#!/bin/bash
# run_m2_pc211.sh CLASSIFICATION_DIR OUTDIR (2026-11-23): rerun the Macaulay2 (and long Python) certificates of the
# release that verify_quick.sh does not run, on pc211.  Each job: timeout 8 h, output OUTDIR/<name>.out, one line per
# job in OUTDIR/results.tsv (name rc seconds).  Compared by hand / by compare_m2.sh with the shipped outputs.
CL=$(cd "$1" && pwd); OUT=$(mkdir -p "$2" && cd "$2" && pwd)
: > "$OUT/results.tsv"
job() {  # job NAME DIR CMD...
    local name=$1 dir=$2; shift 2
    local t0=$(date +%s)
    (cd "$CL/$dir" && timeout -k 60 28800 "$@") > "$OUT/$name.out" 2>&1
    printf '%s\t%s\t%s\n' "$name" "$?" "$(( $(date +%s) - t0 ))" >> "$OUT/results.tsv"
}
export -f job; export CL OUT
{
  # Lemma: exact generic two-generator test on the prime ideal (final1122 item 3), 4 dead components + control
  for J in st110_2220_6 st111_222_19 st111_222_21 st117_222_2 st095_2211_9; do
    for U in "{0,1}" "{0,2}" "{0,3}" "{1,2}" "{1,3}" "{2,3}"; do
      echo "gen2gen_${J}_$(echo $U | tr -d '{},') final1122/item3/geom M2 --script gen2gen.m2 $J $U"
    done
  done
  # Ore-degeneration cross-check of st120_222_6 (final1122 item 2, chk/)
  echo "t0chk final1122/item2/chk M2 --script t0chk.m2"
  # F71/F72: not twisted tensor products / double Ore extensions (final1122 item 6), + positive control
  echo "yy_locus final1122/item6 M2 --script yy_locus.m2"
  echo "yy_doe final1122/item6 M2 --script yy_doe.m2"
  echo "yy_doe_ctrl final1122/item6 M2 --script yy_doe_ctrl.m2"
  # Section 13: dimension-5 bound (about 5 min)
  echo "bound5 twist2 python3 bound5.py"
} | xargs -P ${P:-8} -L 1 bash -c 'job "$@"' _
echo ALL_DONE >> "$OUT/results.tsv"
