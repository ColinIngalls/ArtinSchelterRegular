#!/bin/bash
# import_final.sh J METH  (on m2box, in ~/scratch/classify/m2B/cluster): Magma import of the cluster's
# M2 primes primes/J.METH.primes (METH = svar | eta0) -> ../../stageB/J.cl_METH.log (normal stage-B log).
# Install afterwards with ../install_eta0.sh J J.cl_METH.log (refuses while a Magma B job for J runs).
J=$1; METH=$2; cd ~/scratch/classify/m2B/cluster; mkdir -p tmp
grep -q '^DONE' final/$J.$METH.final.primes || { echo "$J $METH: no finished primes"; exit 1; }
python3 - final/$J.$METH.final.primes > tmp/$J.$METH.primes.m <<'PY'
import sys, re
ps, cur = [], None
for l in open(sys.argv[1]):
    l = l.rstrip('\n')
    if l == 'PRIME': cur = []; ps.append(cur)
    elif l.startswith('PG '): cur.append(re.sub(r'v_(\d+)', r'v[\1]', l[3:]).replace('zz', 'z'))
print('M2Primes := [ ' + ', '.join('[ PR | ' + ', '.join(p) + ' ]' for p in ps) + ' ];')
PY
python3 - tmp/$J.hdr ../m2b_import_final_tail.m tmp/$J.$METH.primes.m ../m2b_import_eta0_final_tail.m $METH > tmp/${J}_importfin_$METH.m <<'PY'
import sys
hdr, tail, pr, tail0 = (open(f).read() for f in sys.argv[1:5])
if sys.argv[5] == 'eta0':
    setup = tail[:tail.index('// ---- m2B step 3')]
    print(hdr + 'S0 := 1;\n' + setup + 'PR<[v]> := PolynomialRing(K, m + NC);\n' + pr + '\n' + tail0)
else:
    i = tail.index('r := OnlyCombo;\nt1')
    print(hdr + tail[:i] + pr + '\n' + tail[i:])
PY
cd tmp && timeout 7200 magma ${J}_importfin_$METH.m < /dev/null > ../../../stageB/$J.fin_$METH.log 2>&1
grep -E '^(ETA0 comps|COMBO|STRATUM .* DONE)|rror' ../../../stageB/$J.fin_$METH.log
