# partial_tree.sh J SRC DST p:k,... PRIMES  (inside the container, cwd ~/scratch/asreg/tree)
# PARTIAL uncertified result from an unfinished node tree: the node files finished (DONE) on ALL listed trees are
# symlinked into DST (same node pieces on every (p, root)), merged (textual dedup), assembled per tree with
# m2b_assemble2.m2 (mod-p step 2), then m2b_interp5x.m2 -> interp/J.METH.partialx.primes.  Decomposes only the
# union of those node pieces.  Log: DST/asm.log.
J=$1; SRC=$2; DST=$3; TREES=$4; PS=$5
read _ m nc N < <(head -1 mats/$J.mat); if [ "$m" = 0 ]; then S=-; M=svar; else S=1; M=eta0; fi
mkdir -p $DST interp; rm -f $DST/*
python3 - $SRC $DST $TREES <<'PY' >> $DST/asm.log
import sys,os,glob
src,dst,trees=sys.argv[1],sys.argv[2],sys.argv[3].split(',')
sets={}
for t in trees:
    p,k=t.split(':'); s=set()
    for f in glob.glob(f'{src}/p{p}_r{k}_Z*.primes'):
        if open(f).read().rstrip().split('\n')[-1].startswith('DONE'): s.add(os.path.basename(f)[len(f'p{p}_r{k}_'):])
    sets[t]=s
common=set.intersection(*sets.values())
print({t:len(s) for t,s in sets.items()}, 'common', len(common))
for t in trees:
    p,k=t.split(':')
    for z in common: os.symlink(os.path.abspath(f'{src}/p{p}_r{k}_{z}'), f'{dst}/p{p}_r{k}_{z}')
PY
for t in ${TREES//,/ }; do p=${t%:*}; k=${t#*:}
  ( python3 merge_nodes.py $DST/merged_p${p}_r$k.nodes $DST/p${p}_r${k}_Z*.primes
    M2 --script m2b_assemble2.m2 mats/$J.mat $p $DST/p${p}_r$k.primes $S $k $DST/merged_p${p}_r$k.nodes > /dev/null 2> $DST/asm.p${p}_r$k.err
    echo "$(date +%m-%d_%H:%M) p$p r$k rc $? $(tail -1 $DST/p${p}_r$k.primes 2>/dev/null)" >> $DST/asm.log ) &
done; wait; echo "$(date +%m-%d_%H:%M) all assembled" >> $DST/asm.log
M2 --script m2b_interp5x.m2 mats/$J.mat interp/$J.$M.partialx.primes $S 8 final $DST $PS > $DST/interpx.out 2> $DST/interpx.err
echo "$(date +%m-%d_%H:%M) interp: $(tail -1 interp/$J.$M.partialx.primes 2>/dev/null) $(grep rror $DST/interpx.err | head -1)" >> $DST/asm.log
