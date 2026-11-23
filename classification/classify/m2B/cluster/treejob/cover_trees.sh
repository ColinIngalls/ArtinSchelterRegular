# cover_trees.sh J DIR p:k,...  (inside the container): m2b_cover_modp.m2 on assembled trees DIR/p<p>_r<k>.primes, in parallel
J=$1; D=$2
read _ m nc N < <(head -1 mats/$J.mat); if [ "$m" = 0 ]; then S=-; else S=1; fi
for t in ${3//,/ }; do p=${t%:*}; k=${t#*:}
  M2 --script m2b_cover_modp.m2 mats/$J.mat $D $p $k $S > $D/cover.p${p}_r$k.out 2> $D/cover.p${p}_r$k.err &
done; wait
echo "cover mod p: $(cat $D/cover.*.err | grep -c 'COVERMODP OK') ok, $(cat $D/cover.*.err | grep -c 'FAILED\|rror') failed"
