#!/bin/bash
# assemble_partial.sh J DIR p:k,...  -- assemble a PARTIAL node tree (finished node files only, e.g. root torus
# node missing) per (p, root) with m2b_assemble2.m2 (mod-p step 2) -> DIR/p<p>_r<k>.primes; then run
# m2b_interp5u.m2 yourself.  The result decomposes only the part of V(I) covered by the finished nodes.
# Node files are first merged with textual dedup (probe/merge_nodes.py): st115_c222 had ~13600 node primes per
# tree but only ~1330 distinct; m2b_assemble2's O(n^2) dedup on the raw files did not finish in 10 min, merged: 3 min.
J=$1; D=$2
for t in ${3//,/ }; do p=${t%:*}; k=${t#*:}
  ( python3 probe/merge_nodes.py $D/merged_p${p}_r$k.nodes $D/p${p}_r${k}_Z*.primes
    /usr/bin/time -v M2 --script m2b_assemble2.m2 mats/$J.mat $p $D/p${p}_r$k.primes - $k $D/merged_p${p}_r$k.nodes > /dev/null 2> $D/asm.p${p}_r$k.err; echo "$(date +%m-%d_%H:%M) p$p r$k rc $? $(tail -1 $D/p${p}_r$k.primes 2>/dev/null)" >> $D/asm.log ) &
done; wait; echo "$(date +%m-%d_%H:%M) all assembled" >> $D/asm.log
