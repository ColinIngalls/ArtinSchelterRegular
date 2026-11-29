"""Support of W_4 = (R V V) cap (V R V) cap (V V R) for the F91 normal form, mod p (z a primitive 12th root,
mu random); two primes.  Prints the words (letters 1..4) with nonzero coefficient."""
import random, re, itertools, sys
def run(p):
    z = next(g for g in range(2, p) if pow(g, 12, p) == 1 and pow(g, 6, p) != 1 and pow(g, 4, p) != 1)
    mu = random.randrange(2, p)
    blk = open('/home/cingalls/as-regular-project/paper_data/maximal_relations.txt').read().split('F91  st117_222_2')[1].split('\nF')[0]
    rels = []
    for line in blk.splitlines()[2:]:
        if not line.strip(): continue
        e = line.strip().replace('^', '**')
        e = re.sub(r'x(\d)\*\*2', r'X\1*X\1', e)
        for i in '1234': e = e.replace('x' + i, 'X' + i)
        rels.append(e)
    # evaluate as dict word -> coeff via a tiny noncommutative polynomial class
    class NC:
        def __init__(s, d): s.d = d
        def __add__(s, o): o = c(o); d = dict(s.d); [d.__setitem__(k, (d.get(k, 0) + v) % p) for k, v in o.d.items()]; return NC(d)
        __radd__ = __add__
        def __neg__(s): return NC({k: -v % p for k, v in s.d.items()})
        def __sub__(s, o): return s + (-c(o))
        def __rsub__(s, o): return c(o) - s
        def __mul__(s, o):
            o = c(o); d = {}
            for k, v in s.d.items():
                for k2, v2 in o.d.items(): d[k + k2] = (d.get(k + k2, 0) + v * v2) % p
            return NC(d)
        def __rmul__(s, o): return c(o) * s
        def __pow__(s, n): r = NC({'': 1}); [r := r * s for _ in range(n)]; return r
    def c(o): return o if isinstance(o, NC) else NC({'': o % p})
    env = {'X%d' % i: NC({str(i): 1}) for i in range(1, 5)}; env.update(z=NC({'': z}), mu=NC({'': mu}))
    R = [{k: v for k, v in eval(e, env).d.items() if v} for e in rels]
    words = [''.join(w) for w in itertools.product('1234', repeat=4)]; idx = {w: i for i, w in enumerate(words)}
    def sub(pos):
        vs = []
        for r in R:
            for u in itertools.product('1234', repeat=2):
                u = ''.join(u); v = [0] * 256
                for k, cf in r.items(): v[idx[u[:pos] + k + u[pos:]]] = cf
                vs.append(v)
        return vs
    # W = solutions of: vector in all three spans.  Compute annihilators and intersect.
    def rref(M):
        M = [r[:] for r in M]; piv = []; i = 0
        for j in range(len(M[0]) if M else 0):
            k = next((k for k in range(i, len(M)) if M[k][j]), None)
            if k is None: continue
            M[i], M[k] = M[k], M[i]; inv = pow(M[i][j], p - 2, p); M[i] = [x * inv % p for x in M[i]]
            for k in range(len(M)):
                if k != i and M[k][j]: f = M[k][j]; M[k] = [(a - f * b) % p for a, b in zip(M[k], M[i])]
            piv.append(j); i += 1
        return M[:i], piv
    def ann(vs):   # basis of the orthogonal complement
        M, piv = rref(vs); free = [j for j in range(256) if j not in piv]; out = []
        for f in free:
            v = [0] * 256; v[f] = 1
            for r, j in zip(M, piv): v[j] = -r[f] % p
            out.append(v)
        return out
    A = ann(sub(0)) + ann(sub(1)) + ann(sub(2))
    W = ann(A)
    return len(W), sorted(words[j] for j in range(256) if any(w[j] for w in W))
r1 = run(1000033); r2 = run(1000213)
print('dimW', r1[0], r2[0], 'same support', r1[1] == r2[1]); print('SUPPORT', ' '.join(r1[1]))
