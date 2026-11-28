#!/usr/bin/env python3
"""Handoff item 2 (ii): is a known algebra a generic member of the family it lies on?  MODULO A PRIME.
For a known algebra in diagonal form (classify/known/etas/<name>.m: Rels with parameters, Nakayama diagonal),
compute at a random point mod P the rank of the differential of
    (params, g in C_eta)  ->  g . R(params)  in Gr(6, V(x)V),
i.e. the span of  d rel_k / d param_j  and  h . rel_k  (h in Lie C_eta), taken modulo R and stacked over k.
C_eta = block-diagonal GL for the eigenvalue multiplicities of the GENERIC eta of the known family.
This is the dimension of the C_eta-saturated known family near the point; it is compared with the dimension
fibre_dim + branch_dim (stage-C MODULI line) of the candidate component it lies on (membership log).
Equal  =>  the known family is dense in that component (its generic member is a generic member).
Derivatives exact (dual numbers mod P); rank mod P is a lower bound for the rank over Q (equal w.h.p.)."""
import re, sys, random
P = 1000000009 - 0   # placeholder, set below
P = 10009            # 10008 = 2^3 3^2 139: contains mu_36 (zeta_4, zeta_9, cube roots)
def inv(x): return pow(x % P, P - 2, P)
class D:                       # dual numbers a + b eps over GF(P), b a vector (one eps per parameter)
    def __init__(s, a, b=None, n=0): s.a = a % P; s.b = b if b is not None else [0] * n
    def _c(s, o): return o if isinstance(o, D) else D(o, [0] * len(s.b))
    def __add__(s, o): o = s._c(o); return D(s.a + o.a, [(x + y) % P for x, y in zip(s.b, o.b)])
    __radd__ = __add__
    def __neg__(s): return D(-s.a, [-x % P for x in s.b])
    def __sub__(s, o): return s + (-s._c(o))
    def __rsub__(s, o): return s._c(o) - s
    def __mul__(s, o): o = s._c(o); return D(s.a * o.a, [(s.a * y + o.a * x) % P for x, y in zip(s.b, o.b)])
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = s._c(o); i = inv(o.a); return D(s.a * i, [((x * o.a - s.a * y) * i * i) % P for x, y in zip(s.b, o.b)])
    def __rtruediv__(s, o): return s._c(o) / s
    def __pow__(s, k):
        r = D(1, [0] * len(s.b))
        if k < 0: return 1 / (s ** (-k))
        for _ in range(k): r = r * s
        return r

def root(n):   # primitive n-th root of unity mod P
    for g in range(2, P):
        z = pow(g, (P - 1) // n, P)
        if all(pow(z, n // q, P) != 1 for q in (2, 3, 5, 7) if n % q == 0): return z

def split_terms(s):
    out, depth, cur = [], 0, ''
    for i, ch in enumerate(s):
        if ch == '(': depth += 1
        if ch == ')': depth -= 1
        if depth == 0 and ch in '+-' and cur.strip() and not cur.rstrip().endswith(('*', '/', '^', '(')):
            out.append(cur); cur = ch if ch == '-' else ''
        else: cur += ch
    out.append(cur); return [t.replace(' ', '') for t in out if t.strip()]

def parse(path):
    t = open(path).read()
    rels = re.search(r'Rels := \[(.*?)\];', t, re.S).group(1)
    rels = [r.strip() for r in re.split(r',\s*\n', rels) if r.strip()]
    params = re.findall(r'FunctionField\(F\d\)|F\d<(\w+)> := FunctionField', t)
    params = re.findall(r'F\d<(\w+)> := FunctionField', t)
    consts = {}
    m = re.search(r'B<(\w+)> := (CyclotomicField\((\d+)\)|NumberField\(Polynomial\(\[RationalField\(\) \| 1, 1, 1\]\)\))', t)
    if m: consts[m.group(1)] = int(m.group(3)) if m.group(3) else 3
    out = []
    for r in rels:
        rel = []
        for term in split_terms(r):
            mm = re.search(r'(?:^|\*)(-?)x(\d)(?:\^2|\*x(\d))$', term)
            a = int(mm.group(2)); b = int(mm.group(3) or a)
            c = term[:mm.start()]
            c = (c + '1') if c in ('', '-') else c
            if mm.group(1) == '-': c = '-' + c if c != '1' else '-1'
            rel.append(((a, b), c))
        out.append(rel)
    return out, params, consts

def rank(rows):
    rows = [r[:] for r in rows]; rk = 0; ncol = len(rows[0]) if rows else 0
    for c in range(ncol):
        piv = next((i for i in range(rk, len(rows)) if rows[i][c] % P), None)
        if piv is None: continue
        rows[rk], rows[piv] = rows[piv], rows[rk]; iv = inv(rows[rk][c])
        rows[rk] = [x * iv % P for x in rows[rk]]
        for i in range(len(rows)):
            if i != rk and rows[i][c]:
                f = rows[i][c]; rows[i] = [(x - f * y) % P for x, y in zip(rows[i], rows[rk])]
        rk += 1
    return rk, rows

def nullspace(rows, n):
    rk, R = rank(rows); piv = []
    for r in R[:rk]: piv.append(next(i for i in range(n) if r[i]))
    basis = []
    for f in [i for i in range(n) if i not in piv]:
        v = [0] * n; v[f] = 1
        for r, pc in zip(R[:rk], piv): v[pc] = -r[f] % P
        basis.append(v)
    return basis

def analyse(path, eta_mult_blocks, seed=1):
    random.seed(seed)
    rels, params, consts = parse(path)
    n = len(params)
    env = {k: root(v) for k, v in consts.items()}
    vals = {}
    for j, p in enumerate(params):
        e = [0] * n; e[j] = 1; vals[p] = D(random.randrange(2, P - 1), e)
    env.update(vals)
    if 'X^2 + alpha^4' in open(path).read():        # Q, V: r1 = sqrt(-alpha^4) = zeta_4 alpha^2
        env['r1'] = root(4) * vals['alpha'] ** 2
    idx = lambda a, b: 4 * (a - 1) + (b - 1)
    R = []          # rows: (value vector, derivative vectors)
    for rel in rels:
        v = [D(0, n=n) for _ in range(16)]
        for (a, b), c in rel:
            cv = eval(c.replace('^', '**'), {}, env)
            v[idx(a, b)] = v[idx(a, b)] + cv
        R.append(v)
    R0 = [[x.a for x in r] for r in R]
    assert rank(R0)[0] == 6
    perp = nullspace(R0, 16)          # functionals phi with phi(r) = 0
    def proj(vec): return [sum(f[i] * vec[i] for i in range(16)) % P for f in perp]
    tang = []
    for j in range(n):
        tang.append(sum((proj([x.b[j] for x in r]) for r in R), []))
    # Lie C_eta: e_{ij} for i, j in the same eigen-block: x_j -> x_i (on V), acting on x_a x_b by derivation
    for blk in eta_mult_blocks:
        for i in blk:
            for j in blk:
                vecs = []
                for r in R0:
                    w = [0] * 16
                    for a in range(1, 5):
                        for b in range(1, 5):
                            c = r[idx(a, b)]
                            if not c: continue
                            if a == j: w[idx(i, b)] = (w[idx(i, b)] + c) % P
                            if b == j: w[idx(a, i)] = (w[idx(a, i)] + c) % P
                    vecs.append(proj(w))
                tang.append(sum(vecs, []))
    return rank(tang)[0], n, params

if __name__ == '__main__':
    base = '/home/cingalls/as-regular-project/classify/known/etas/'
    for name, blocks in [(a.split(':')[0], [[int(c) for c in b] for b in a.split(':')[1].split('|')]) for a in sys.argv[1:]]:
        r, n, ps = analyse(base + name + '.m', blocks)
        r2, _, _ = analyse(base + name + '.m', blocks, seed=2)
        print('%-18s params %-22s C_eta blocks %-14s  rank of saturated family = %d (seed 2: %d)' % (name, ','.join(ps), blocks, r, r2))
