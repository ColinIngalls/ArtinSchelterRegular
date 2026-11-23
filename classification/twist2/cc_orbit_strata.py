import itertools, math, json, collections, sys
exec(open('cc_orbits.py').read().split('fin = json.load')[0])
from strata_lib import snf, inv_unimod, hnf
PERMS = list(itertools.permutations(range(4)))
def pv(v, p):
    o = [0] * 4
    for i in range(4): o[p[i]] = v[i]
    return tuple(o)
def key(T, E, NN):   # kernel lattice {v in Lambda^sat : eta^v = 1}, canonical up to S4 (Galois-invariant)
    D, U, V = snf([list(a) for a in T]); r = sum(1 for i in range(min(len(D), 4)) if D[i][i]); Vi = inv_unimod(V)
    B = [Vi[i] for i in range(r)]
    vals = [sum(e * b for e, b in zip(E, bb)) % NN for bb in B]
    Dk, Uk, Vk = snf([vals + [NN]])
    gens = [[Vk[i][j] for i in range(r)] for j in range(1, r + 1)]
    L = [[sum(g[i] * B[i][c] for i in range(r)) for c in range(4)] for g in gens]
    return min(hnf([pv(v, p) for v in L]) for p in PERMS)
P = json.load(open('/home/cingalls/as-regular-project/classify/strata.json'))
skey = {}
for s in P:
    skey.setdefault(key([tuple(a) for a in s['T']], s['e'], s['N']), []).append(s['id'])
B = json.load(open('stageB_summary_m2box_1009.json'))
fin = json.load(open('cc_final_values.json'))
bystr = collections.defaultdict(list)
for n, v in fin.items(): bystr[int(n[2:5])].append('%d:%s' % (v[0], v[1]))
for q in (4, 8):
    orbs = sorted({canon(F, q) for F in itertools.product(range(q), repeat=4) if math.gcd(q, *F) == 1})
    print('\nq=%d' % q)
    for F in orbs:
        E = [(2 * f + q) % (2 * q) for f in F]
        T = frozenset(a for a in ATOMS if sum(e * x for e, x in zip(E, a)) % (2 * q) == 0)
        if not T or not survives(T, False): continue
        ids = skey.get(key(sorted(T), E, 2 * q), ['?'])
        info = []
        for i in ids:
            if i == '?': info.append('NOT FOUND'); continue
            st = B[str(i)]['status']; vals = collections.Counter(bystr.get(i, []))
            info.append('st%03d %s rank%d regular-cands=%d minimal values=%s' % (i, st, P[i-1]['rank'], sum(vals.values()), dict(vals)))
        print('  ', F, '; '.join(info))

print('\n=== allowed values that can be minimal at all (q == 2-part of the branch order of S(eta) in nu terms) ===')
def nubranch2(T, F, q):
    # order of nu restricted to Lambda^sat, then its 2-part (power twists remove the odd part)
    D, U, V = snf([list(a) for a in sorted(T)]); r = sum(1 for i in range(min(len(D), 4)) if D[i][i]); Vi = inv_unimod(V)
    vals = [sum(f * b for f, b in zip(F, Vi[i])) % q for i in range(r)]
    m = q // math.gcd(q, *vals)
    return m & -m
for q in (4, 8):
    orbs = sorted({canon(F, q) for F in itertools.product(range(q), repeat=4) if math.gcd(q, *F) == 1})
    for F in orbs:
        E = [(2 * f + q) % (2 * q) for f in F]
        T = frozenset(a for a in ATOMS if sum(e * x for e, x in zip(E, a)) % (2 * q) == 0)
        if not T or not survives(T, False): continue
        b = nubranch2(T, F, q)
        ids = skey.get(key(sorted(T), E, 2 * q), ['?'])
        print('q=%d %s branch 2-order %d -> %s  (st%s)' % (q, F, b, 'CAN BE MINIMAL' if b == q else 'always twists lower', ids))
