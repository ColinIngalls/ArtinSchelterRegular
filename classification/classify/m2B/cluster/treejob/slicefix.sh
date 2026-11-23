# slicefix.sh LIST P  (inside the container, cwd ~/scratch/asreg/tree): for each fixed-locus combo mat in LIST
# (fixed/*.mat), one m2b_slice.m2 process (minors, projective chart), d = nc-1 .. 0 descending, stop at the first
# nonempty slice (= top projective dimension of that combo's fixed locus; degree + witness residue degrees if 0-dim)
# -> slice/fixed/<name>.out
P=$2; mkdir -p slice/fixed
for f in $(cat $1); do n=$(basename $f .mat); nc=$(head -1 $f | cut -d' ' -f3)
  DL=$(seq -s, $((nc-1)) -1 0)
  M2 --script m2b_slice.m2 $f - $P 1 $DL 1 slice/fixed/$n.out stop > /dev/null 2> slice/fixed/$n.err &
done; wait
