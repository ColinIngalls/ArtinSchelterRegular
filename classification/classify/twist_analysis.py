"""Continuous (and finite) automorphism twists, combinatorially, per candidate component.
tau = diag(exp a), a in Q^4 mod scalars (a_4 = 0), is an automorphism iff <a, content(w)> = h(a)
is the same for all live words w.  Twisting (a*b = a tau(b)) multiplies omega[w] by
exp(-(a_w2 + 2 a_w3 + 3 a_w4)) and eta by exp(4a - h) (from the rotation rule).
Isomorphism classes in a stratum are coordinatised by (eta, Lambda-monomials of c) (note 1.1),
so the twist orbit dimension is the rank of a -> (4a - h 1, -sum_w m_w phi_w(a)).
g_S = the a keeping every atom of the stratum satisfied (<a, t> = h for all word contents t):
these twists stay in the stratum, hence (G_S connected) map the family to itself.
Other directions move eta off the stratum: the generic twist satisfies only T' (atoms t with
<a, t - c0> = 0 on all of g) -> the family is a twist of a subfamily of a family over a stratum
with atom set T' (lower rank)."""
import json, re, glob, os, collections
from fractions import Fraction as Fr
from atoms import canonical, closure

def rank(rows):
    A = [[Fr(x) for x in r] for r in rows]; r = 0
    ncol = len(A[0]) if A else 0
    for c in range(ncol):
        p = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if p is None: continue
        A[r], A[p] = A[p], A[r]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c] / A[r][c]; A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        r += 1
    return r

def nullspace(rows, n):
    """basis of {x in Q^n : row . x = 0}"""
    A = [[Fr(x) for x in r] for r in rows]; piv = []; r = 0
    for c in range(n):
        p = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if p is None: continue
        A[r], A[p] = A[p], A[r]; A[r] = [x / A[r][c] for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c]; A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c); r += 1
    basis = []
    for fcol in [c for c in range(n) if c not in piv]:
        v = [Fr(0)] * n; v[fcol] = Fr(1)
        for i, pc in enumerate(piv): v[pc] = -A[i][fcol]
        basis.append(v)
    return basis

strata = {s['id']: s for s in json.load(open('strata.json'))}
canon_to_strata = collections.defaultdict(list)
for s in strata.values():
    S = {tuple(sum(1 for x in w if x == str(v)) for v in range(1, 5)) for w in s['words']}
    canon_to_strata[canonical(closure(list(S)))].append(s['id'])

def analyse(name, live):
    sid = int(name[2:5]); s = strata[sid]
    words = [tuple(int(x) for x in w) for w in s['words']]
    cont = lambda w: tuple(sum(1 for x in w if x == v) for v in range(1, 5))
    S = sorted({cont(w) for w in words})
    lw = [words[k - 1] for k in live]
    c0 = cont(lw[0])
    # g: a in Q^3 (a_4 = 0) with <a, c - c0> = 0 for live c
    g = nullspace([[cont(w)[i] - c0[i] for i in range(3)] for w in lw], 3)
    g = [v + [Fr(0)] for v in g]
    gS = nullspace([[t[i] - c0[i] for i in range(3)] for t in S], 3)
    gS = [v + [Fr(0)] for v in gS]
    Lam = nullspace([[cont(w)[i] for w in lw] for i in range(4)] + [[1] * len(lw)], len(lw))
    def image(a):
        h = sum(a[i] * c0[i] for i in range(4))
        phi = [a[w[1] - 1] + 2 * a[w[2] - 1] + 3 * a[w[3] - 1] for w in lw]
        return [4 * a[i] - h for i in range(4)] + [-sum(m[k] * phi[k] for k in range(len(lw))) for m in Lam]
    r = rank([image(a) for a in g]) if g else 0
    rS = rank([image(a) for a in gS]) if gS else 0
    Tp = [t for t in S if all(sum(a[i] * (t[i] - c0[i]) for i in range(4)) == 0 for a in g)]
    target = sorted(canon_to_strata.get(canonical(closure(Tp)), [])) if len(Tp) < len(S) else [sid]
    return {'dimG': len(g), 'dimG_S': len(gS), 'orbit': r, 'orbit_S': rS,
            'atoms': len(S), 'atoms_twisted': len(Tp), 'twist_target_strata': target}

if __name__ == '__main__':
    import sys
    D = sys.argv[1] if len(sys.argv) > 1 else 'stageI/test_0930'
    out = {}
    for f in sorted(glob.glob(D + '/st*.log')):
        n = os.path.basename(f)[:-4]
        txt = re.sub(r'\s+', ' ', open(f).read())
        live = [int(x) for x in re.search(r'ISUPPORT \d+ \S+ \S+ \[([^\]]*)\]', txt).group(1).split(',')]
        out[n] = analyse(n, live)
    json.dump(out, open(D + '/twists.json', 'w'), indent=1)
    c = collections.Counter((v['dimG'], v['dimG_S'], v['orbit'], v['orbit_S'], v['atoms_twisted'] < v['atoms']) for v in out.values())
    print('(dimG, dimG_S, orbit, orbit_S, leaves stratum): count')
    for k, n in sorted(c.items()): print(' ', k, n)
