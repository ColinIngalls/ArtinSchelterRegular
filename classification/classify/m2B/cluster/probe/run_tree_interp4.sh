#!/bin/bash
# run_tree_interp4.sh J POOL TIMEOUT [NPRIMES=2] [MAXDEPTH=6] (env TORUS_MULT, default 4) (step-1 node trees + mod-p step 2 in m2b_assemble2.m2): node trees (node_driver.py) for NPRIMES good primes x all primitive roots,
# then m2b_interp5.m2 (final mode) -> interp/J.METH.final.primes (send_finals.sh ships it to m2box)
cd ~/as-regular-project/classify/m2B/cluster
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
D=trees1/$J; mkdir -p $D; export NODE_FLAGS=nofinal ASSEMBLER=m2b_assemble2.m2
echo "$(date +%m-%d_%H:%M) $J N=$N primes $PS roots $U maxdepth $MD torus_mult ${TORUS_MULT:-4}" >> $D/run.log
python3 node_driver2.py mats/$J.mat $S $D $TO $POOL $T $MD
echo "$(date +%m-%d_%H:%M) trees done: $(grep -c 'TREE DONE' $D/driver.log) ok, $(grep -c 'TREE FAILED' $D/driver.log) failed" >> $D/run.log
[ "$(grep -c 'TREE FAILED' $D/driver.log)" = 0 ] || { echo "$(date +%m-%d_%H:%M) not interpolating: failed trees" >> $D/run.log; exit 1; }
/usr/bin/time -v M2 --script m2b_interp5.m2 mats/$J.mat interp/$J.$M.final.primes $S 8 final $D $PS > $D/interp.out 2> $D/interp.err
echo "$(date +%m-%d_%H:%M) interp: $(tail -1 interp/$J.$M.final.primes 2>/dev/null) $(grep rror $D/interp.err | head -1)" >> $D/run.log
