"""All closed atom sets and branches for (n, d) (small cases); max p-part of branch orders of nu = (-1)^{d+1} eta.
Usage: cc_branches_general.py n d [strata.json]"""
import itertools, math, sys, json
from fractions import Fraction as Fr
from strata_lib import snf, hnf, in_lattice, inv_unimod
n, d = int(sys.argv[1]), int(sys.argv[2])
def root(w):
    for p in range(1, d + 1):
        if d % p == 0 and w[:p] * (d // p) == w: return w[:p]
atoms = sorted({tuple(root(w).count(i) for i in range(n)) for w in itertools.product(range(n), repeat=d)})
def closure(S):
    H = hnf(S); return frozenset(a for a in atoms if in_lattice(a, H))
closed = set(); fr = {closure([a]) for a in atoms}
while fr:
    closed |= fr; fr = {closure(list(T) + [a]) for T in fr for a in atoms if a not in T} - closed
ps = [p for p in range(2, d + 1) if d % p == 0 and all(p % q for q in range(2, p))]
sgn = Fr(0) if d % 2 else Fr(1, 2)        # nu = (-1)^{d+1} eta: extra 1/2 * |v| for even d
best = {p: (0, None) for p in ps}; nbr = 0
for T in closed:
    Tl = sorted(T); D, U, V = snf([list(a) for a in Tl]); r = sum(1 for i in range(min(len(D), n)) if D[i][i])
    dd = [D[i][i] for i in range(r)]; Vi = inv_unimod(V)
    B = [Vi[i] for i in range(r)]
    def w(a): return [sum(a[j] * V[j][i] for j in range(n)) for i in range(n)]
    for k in itertools.product(*[range(x) for x in dd]):
        vals = [Fr(k[i], dd[i]) for i in range(r)]            # eta-class on basis B (trivial on Lambda)
        ok = all(any(w(a)[i] for i in range(r, n)) or sum(vals[i] * w(a)[i] for i in range(r)) % 1 != 0
                 for a in atoms if a not in T)
        if not ok: continue
        nbr += 1
        nuv = [(vals[i] + sgn * sum(B[i])) % 1 for i in range(r)]
        m = math.lcm(1, *[x.denominator for x in nuv])
        for p in ps:
            kp = 0; mm = m
            while mm % p == 0: mm //= p; kp += 1
            if kp > best[p][0]: best[p] = (kp, Tl)
print('n=%d d=%d atoms=%d closed=%d branches=%d' % (n, d, len(atoms), len(closed), nbr))
for p in ps: print('  p=%d: max v_p(nu-branch order) = %d, e.g. T=%s' % (p, best[p][0], best[p][1]))
if len(sys.argv) > 3:
    for s in json.load(open(sys.argv[3])):
        T = [tuple(a) for a in s['T']]; N = s['N']
        D, U, V = snf([list(a) for a in T]); r = sum(1 for i in range(min(len(D), n)) if D[i][i]); Vi = inv_unimod(V)
        nuv = [(Fr(sum(e * b for e, b in zip(s['e'], Vi[i])), N) + sgn * sum(Vi[i])) % 1 for i in range(r)]
        m = math.lcm(1, *[x.denominator for x in nuv])
        print('  stratum %d rank %d T=%s N=%d nu-branch order %d' % (s['id'], s['rank'], T, N, m))
