"""Exact placement of a (point or parametric) diagonal eta in the strata of the classification.

A locus is a coset  C = { exp(2 pi i (e + t P)) : t in R^k }  of a subtorus of G_m^4, e in Q^4 (mod Z^4),
P in Z^{k x 4} (k = 0: a point).  S(C) = atoms a with a.P = 0 and a.e in Z (= S(eta) at the generic eta of C).
A stratum (T, N, e_st, P_st) is the set of eta with S(eta) = T on the branch exp(2 pi i (e_st/N + t P_st)).
eta in that branch  <=>  (eta-log - e_st/N) . b in Z for every b in Lam = Z^4 cap P_st^perp  (rational subspace).
Strata are listed up to S_4 x Galois, so we try every permutation and every Galois exponent g (e -> g e).
Inverting eta (Q = eta^-1) is the Galois exponent g = -1 together with t -> -t, so S and the stratum of eta
and of eta^-1 always agree.  Everything is integer / Fraction arithmetic: EXACT."""
import sys, os, json, itertools
from fractions import Fraction as Fr
from math import gcd
sys.path.insert(0, os.path.expanduser('~/as-regular-project/classify'))
from atoms import ATOMS, PERMS, permute, canonical
from lattice import smith

def lcm(a, b): return a * b // gcd(a, b)

def kernel(P):
    """Z-basis of {b in Z^4 : P b = 0} (P = list of rows)."""
    if not P: return [tuple(int(i == j) for j in range(4)) for i in range(4)]
    U, D, V = smith([list(r) for r in P])
    r = sum(1 for i in range(min(len(P), 4)) if D[i][i])
    return [tuple(V[i][j] for i in range(4)) for j in range(r, 4)]

def dot(a, b): return sum(x * y for x, y in zip(a, b))
def frac(x): return x - (x.numerator // x.denominator)

def S_of(e, P):
    return frozenset(a for a in ATOMS if all(dot(a, p) == 0 for p in P) and frac(dot(a, e)) == 0)

J = lambda x: json.loads(x) if isinstance(x, str) else x
STRATA = json.load(open(os.path.expanduser('~/as-regular-project/classify/strata.json')))
for s in STRATA:
    s['Tset'] = frozenset(tuple(a) for a in J(s['T']))
    s['Nn'] = int(s['N']); s['ee'] = J(s['e']); s['PP'] = J(s['P'])
    s['Lam'] = kernel(s['PP']); s['can'] = canonical(s['Tset'])

def den(e): 
    d = 1
    for x in e: d = lcm(d, Fr(x).denominator)
    return d

def locate(e, P):
    """strata ids (st['id']) whose branch contains the generic point of the locus (e, P), with (perm, g)."""
    e = [Fr(x) for x in e]; hits = {}
    can = canonical(S_of(e, P))
    for st in STRATA:
        if st['can'] != can: continue
        M = lcm(den(e), st['Nn'])
        for p in PERMS:
            ep = [e[p[i]] for i in range(4)]; Pp = [permute(r, p) for r in P]
            if S_of(ep, Pp) != st['Tset']: continue
            for g in range(1, M + 1):
                if gcd(g, M) != 1: continue
                d = [g * x - Fr(y, st['Nn']) for x, y in zip(ep, st['ee'])]
                if all(frac(dot(b, d)) == 0 for b in st['Lam']):
                    hits.setdefault(st['id'], (p, g)); break
    return hits

def restrict(e, P, a):
    """sub-cosets of (e, P) on which eta^a = 1 (a.P != 0)."""
    c = [dot(a, p) for p in P]
    U, D, V = smith([[x] for x in c])            # U c V = D, V = [[+-1]]
    g = D[0][0] * V[0][0]
    P2 = [[sum(U[i][j] * P[j][k] for j in range(len(P))) for k in range(4)] for i in range(len(P))]
    # now (a . row_i of P2) = g for i = 0, 0 otherwise; condition a.e + g s_1 in Z
    out = []
    for m in range(abs(g)):
        s1 = (m - dot(a, e)) / g
        out.append(([x + s1 * y for x, y in zip(e, P2[0])], P2[1:]))
    return out

def key(e, P):
    L = kernel(P)
    rowsp = tuple(sorted(tuple(r) for r in L))
    return (rowsp, tuple(frac(dot(b, e)) for b in L))

def sub_loci(e, P):
    """all cosets reached by imposing extra atoms (special points/subfamilies), with their generic S."""
    e = [Fr(x) for x in e]; seen = {}; todo = [(e, [list(r) for r in P])]
    while todo:
        ee, PP = todo.pop(); k = key(ee, PP)
        if k in seen: continue
        S = S_of(ee, PP); seen[k] = (ee, PP, S)
        for a in ATOMS:
            if a in S or not PP or all(dot(a, p) == 0 for p in PP): continue
            todo.extend(restrict(ee, PP, a))
    return list(seen.values())

def in_closure(e, P, st):
    """(perm, g) if the locus (e, P) lies in the CLOSED coset e_st/N + span P_st (closure of the branch), else None."""
    e = [Fr(x) for x in e]; M = lcm(den(e), st['Nn'])
    for p in PERMS:
        ep = [e[p[i]] for i in range(4)]; Pp = [permute(r, p) for r in P]
        if any(dot(b, r) for b in st['Lam'] for r in Pp): continue
        for g in range(1, M + 1):
            if gcd(g, M) == 1 and all(frac(dot(b, [g * x - Fr(y, st['Nn']) for x, y in zip(ep, st['ee'])])) == 0
                                      for b in st['Lam']):
                return p, g
    return None

def contained(e1, P1, e2, P2):
    """(perm, g) with  perm.g.(locus 1) subset of (locus 2)  (both closed cosets), else None."""
    e1 = [Fr(x) for x in e1]; e2 = [Fr(x) for x in e2]; K = kernel(P2); M = lcm(den(e1), den(e2))
    for p in PERMS:
        ep = [e1[p[i]] for i in range(4)]; Pp = [permute(r, p) for r in P1]
        if any(dot(b, r) for b in K for r in Pp): continue
        for g in range(1, M + 1):
            if gcd(g, M) == 1 and all(frac(dot(b, [g * x - y for x, y in zip(ep, e2)])) == 0 for b in K):
                return p, g
    return None
