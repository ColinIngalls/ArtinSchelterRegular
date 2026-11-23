#!/bin/bash
# compare_eta0.sh stNNN_cK [reflog]: are the components in stageB/stNNN_cK.eta0.log the same ideals
# (over F = K(s)) as those in the reference stage-B log?  Runs on m2box.
J=$1; REF=${2:-$J.log}; NEW=${3:-$J.eta0.log}; W=$(cd "$(dirname "$0")" && pwd)/work
ssh m2box "cd ~/scratch/classify/stageB && cat $REF" > $W/$J.ref.log
ssh m2box "cd ~/scratch/classify/stageB && cat $NEW" > $W/$J.new.log
python3 - $W/$J.hdr $W/$J.ref.log $W/$J.new.log > $W/${J}_cmp.m <<'PY'
import sys, collections
hdr = open(sys.argv[1]).read()
def comps(f):
    d = collections.OrderedDict()
    for l in open(f):
        if l.startswith('GEN '):
            p = l.split(' ', 1)[1]
            # GEN id [ r ] ci poly
            i = p.index(']'); rest = p[i+1:].strip().split(' ', 1)
            d.setdefault(rest[0], []).append(rest[1].strip())
    return list(d.values())
a, b = comps(sys.argv[2]), comps(sys.argv[3])
L = lambda cs: '[ ' + ', '.join('ideal< R | [ R | ' + ', '.join(c) + ' ] >' for c in cs) + ' ]'
print(hdr)
print('K<z> := CyclotomicField(N); F<s1> := RationalFunctionField(K); R<[c]> := PolynomialRing(F, NC);')
print('A := %s; B := %s;' % (L(a), L(b)))
print('printf "ref %o new %o  ref-in-new %o new-in-ref %o\\n", #A, #B, #[Q : Q in A | exists{Q1 : Q1 in B | Q1 eq Q}], #[Q : Q in B | exists{Q1 : Q1 in A | Q1 eq Q}];')
print('quit;')
PY
scp -q $W/${J}_cmp.m m2box:scratch/classify/m2B/
ssh m2box "cd ~/scratch/classify/m2B && magma -b ${J}_cmp.m < /dev/null"
