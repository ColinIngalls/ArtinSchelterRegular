#!/usr/bin/env python3
"""Caines' convention vs ours, EXACT over QQ.
Our (eq:TW): omega[u1u2u3u4] = eta_{u1} omega[u2u3u4u1].  Caines (Prop 4.0.10):
coef(x_i1 x_i2 x_i3 x_i4) = a_{i4} coef(x_i4 x_i1 x_i2 x_i3), Q = diag(a).
For a family of maximal_relations.txt at a rational point: compute omega = (R V V) cap (V R V) cap (V V R)
(exact rational elimination), read off eta and a from the nonzero coefficients, print both.
usage: conv_check.py RELFILE LABEL name=value ...      (or LABEL = poly for k[x1..x4])"""
import sys, re, itertools
from fractions import Fraction as Fr

def parse(relfile, label, vals):
    txt = open(relfile).read().split('\n')
    i = next(k for k, l in enumerate(txt) if l.split()[:1] == [label])
    head = txt[i]; rels = []
    for l in txt[i + 1:]:
        if not l.startswith('  '): break
        rel = {}
        for t in l.strip().split(' + '):
            m = re.search(r'(?:^|\*)x(\d)(?:\^2|\*x(\d))$', t)
            a = int(m.group(1)); b = int(m.group(2) or a)
            c = t[:m.start()] if m.start() > 0 else '1'
            c = '-1' if c == '-' else c
            c = re.sub(r'\b(\d+)\b', r'Fr(\1)', c.replace('^', '**'))
            rel[(a, b)] = rel.get((a, b), 0) + Fr(eval(c, {'Fr': Fr}, vals))
        rels.append(rel)
    return head, rels

def nullspace(rows, n):
    """exact RREF nullspace of a list of sparse rows {col: Fr}"""
    piv = {}
    for r in rows:
        r = {k: v for k, v in r.items() if v}
        for c in sorted(piv):
            if c in r:
                f = r[c]; pr = piv[c]
                for k, v in pr.items(): r[k] = r.get(k, 0) - f * v
                r = {k: v for k, v in r.items() if v}
        if r:
            c = min(r); f = r[c]; r = {k: v / f for k, v in r.items()}
            for c2 in piv:
                if c in piv[c2]:
                    g = piv[c2][c]
                    for k, v in r.items(): piv[c2][k] = piv[c2].get(k, 0) - g * v
                    piv[c2] = {k: v for k, v in piv[c2].items() if v}
            piv[c] = r
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        v = {f: Fr(1)}
        for c, r in piv.items():
            if f in r: v[c] = -r[f]
        basis.append(v)
    return basis

def omega(rels):
    W = list(itertools.product(range(1, 5), repeat=4)); idx = {w: k for k, w in enumerate(W)}
    M = list(itertools.product(range(1, 5), repeat=2)); midx = {m: k for k, m in enumerate(M)}
    # complement R^perp: functionals f on VV with f(r) = 0 for r in R
    Rrows = [{midx[m]: c for m, c in r.items()} for r in rels]
    perp = nullspace(Rrows, 16)
    eqs = []
    for pos in range(3):
        for f in perp:
            for rest in itertools.product(range(1, 5), repeat=2):
                eq = {}
                for mk, fv in f.items():
                    m = M[mk]; w = list(rest); w[pos:pos] = list(m)
                    eq[idx[tuple(w)]] = fv
                eqs.append(eq)
    ns = nullspace(eqs, 256)
    assert len(ns) == 1, len(ns)
    return {W[k]: v for k, v in ns[0].items()}

if __name__ == '__main__':
    label = sys.argv[2]
    vals = {a.split('=')[0]: Fr(a.split('=')[1]) for a in sys.argv[3:]}
    if label == 'poly':
        head = 'k[x1..x4]'; rels = [{(i, j): Fr(1), (j, i): Fr(-1)} for i in range(1, 5) for j in range(i + 1, 5)]
    else:
        head, rels = parse(sys.argv[1], label, vals)
    w = omega(rels)
    eta, a = {}, {}
    for u, c in w.items():
        rot = u[1:] + u[:1]            # u2u3u4u1
        eta.setdefault(u[0], set()).add(c / w[rot])          # omega[u] = eta_{u1} omega[u2u3u4u1]
        i = u; cyc = (u[3],) + u[:3]   # i4 i1 i2 i3
        a.setdefault(u[3], set()).add(c / w[cyc])            # coef(i1..i4) = a_{i4} coef(i4 i1 i2 i3)
    print(head.split('  ')[0], dict(vals))
    print('  #terms', len(w))
    for name, d in (('eta', eta), ('a (Caines Q)', a)):
        assert all(len(s) == 1 for s in d.values()), d
        print('  %-13s' % name, [str(d[i].pop()) if i in d else '?' for i in range(1, 5)])
