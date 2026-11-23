# slicek.sh J P "d1 d2 ..." [extra args]  (inside the container, cwd ~/scratch/asreg/tree): one m2b_slice_kernel.m2
# process per d, in parallel (nosat: empty at d <=> the rank-locus has projective dimension < d) -> slice/J.k.d<d>.out
J=$1; P=$2; DL=$3; shift 3
mkdir -p slice
for d in $DL; do
  M2 --script m2b_slice_kernel.m2 mats/$J.mat - $P 1 $d 1 slice/$J.k.d$d.out nosat "$@" > /dev/null 2> slice/$J.k.d$d.err &
done; wait
grep -h "^D" slice/$J.k.d*.out
