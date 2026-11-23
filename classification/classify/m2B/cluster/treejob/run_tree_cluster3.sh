#!/bin/bash
# run_tree_cluster3.sh = run_tree_cluster.sh with node_driver3.py (resplit old timeouts) and m2b_interp5x.m2 (uncertified, ext fields) -> interp/J.METH.uncertx.primes (NOT copied to out/)
# run_tree_cluster.sh J POOL TIMEOUT [NPRIMES=2] [MAXDEPTH=6]  (env TORUS_MULT, default 4)
# Cluster version of probe/run_tree_interp4.sh, run INSIDE the M2 container from ~/scratch/asreg/tree:
# step-1 node trees (node_driver3.py, nodes m2b_node.m2 nofinal, assembler m2b_assemble2.m2 = mod-p step 2) for
# NPRIMES good primes x all primitive roots -> trees1/J; then the mod-p covering test (m2b_cover_modp.m2) on every
# tree in parallel -> trees1/J/cover.*.err; then m2b_interp5.m2 final (exact, incl. the covering certificate over K)
# -> interp/J.METH.final.primes, copied to ../out/ when CERTIFIED (the relay ships it to m2box).
J=$1; POOL=${2:-10}; TO=${3:-1200}; NP=${4:-2}; MD=${5:-6}
read _ m nc N < <(head -1 mats/$J.mat)
if [ "$m" = 0 ]; then S=-; M=svar; else S=1; M=eta0; fi
PS=$(python3 -c "
N=$N
isp=lambda n: n>1 and all(n%d for d in range(2,int(n**.5)+1))
ps=[];q=2**15
while len(ps)<$NP:
    q+=1
    if isp(q) and (q-1)%N==0 and (N%2==1 or ((q-1)//N)%2==1): ps.append(q)
print(','.join(map(str,ps)))")
U=$(python3 -c "from math import gcd; N=$N; print(' '.join(str(k) for k in range(1,max(N,2)) if gcd(k,N)==1) if N>2 else '1')")
T=$(for p in ${PS//,/ }; do for k in $U; do echo -n "$p:$k,"; done; done); T=${T%,}
D=trees1/$J; mkdir -p $D interp; export NODE_FLAGS=nofinal ASSEMBLER=m2b_assemble2.m2
log() { echo "$(date +%m-%d_%H:%M) $*" >> $D/run.log; }
log "$J N=$N primes $PS roots $U pool $POOL T $TO maxdepth $MD torus_mult ${TORUS_MULT:-4} host $(hostname)"
python3 node_driver3.py mats/$J.mat $S $D $TO $POOL $T $MD
log "trees done: $(grep -c 'TREE DONE' $D/driver.log) ok, $(grep -c 'TREE FAILED' $D/driver.log) failed"
[ "$(grep -c 'TREE FAILED' $D/driver.log)" = 0 ] || { log "not interpolating: failed trees"; exit 1; }
for p in ${PS//,/ }; do for k in $U; do
  M2 --script m2b_cover_modp.m2 mats/$J.mat $D $p $k $S > $D/cover.p${p}_r$k.out 2> $D/cover.p${p}_r$k.err &
done; done
M2 --script m2b_interp5x.m2 mats/$J.mat interp/$J.$M.uncertx.primes $S 8 final $D $PS > $D/interp.out 2> $D/interp.err
log "interp: $(tail -1 interp/$J.$M.uncertx.primes 2>/dev/null) $(grep rror $D/interp.err | head -1)"
wait
log "cover mod p: $(cat $D/cover.*.err | grep -c 'COVERMODP OK') ok, $(cat $D/cover.*.err | grep -c 'FAILED\|rror') failed"
