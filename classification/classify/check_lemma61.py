# Exact check (over F_p, p = 1 mod lcm N) of Lemma 6.1 on all 136 strata:
#  Phi_eta(w1 w2 w3 w4) = eta_{w4} w4 w1 w2 w3 ; omega twisted iff Phi_eta omega = omega
#  t in G_T^0 ; chi = t^kappa(a) ; pi(t) = t^4 / chi
#  omega^t[w] = omega[w] t_{w2}^-1 t_{w3}^-2 t_{w4}^-3  is Phi_{eta pi(t)}-twisted, and
#  rowspace M(omega^t) = (1 (x) t^-1) R  = relation space of the Zhang twist D(omega)^t  (x_a*x_b = t_b x_a x_b)
import json, random, itertools, sys, os
from fractions import Fraction
strata = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'strata.json')))
NL = 10080
p = next(q for q in range(NL * 1000 + 1, 10**9, NL) if all(q % d for d in range(2, int(q**.5) + 1)))
def gen(p):
    fs = [d for d in range(2, p) if (p - 1) % d == 0 and all(d % e for e in range(2, d))]
    for g in range(2, p):
        if all(pow(g, (p - 1) // f, p) != 1 for f in fs): return g
g = gen(p); inv = lambda x: pow(x % p, p - 2, p)
def rank(rows):
    A = [r[:] for r in rows]; rk = 0; ncol = len(A[0]) if A else 0
    for c in range(ncol):
        piv = next((i for i in range(rk, len(A)) if A[i][c] % p), None)
        if piv is None: continue
        A[rk], A[piv] = A[piv], A[rk]; iv = inv(A[rk][c])
        A[rk] = [x * iv % p for x in A[rk]]
        for i in range(len(A)):
            if i != rk and A[i][c] % p:
                f = A[i][c]; A[i] = [(x - f * y) % p for x, y in zip(A[i], A[rk])]
        rk += 1
    return rk
def nullspace_int(rows, n):   # integer basis of {v in Q^n : rows v = 0}
    A = [[Fraction(x) for x in r] for r in rows]; piv = []; rk = 0
    for c in range(n):
        i = next((i for i in range(rk, len(A)) if A[i][c] != 0), None)
        if i is None: continue
        A[rk], A[i] = A[i], A[rk]; A[rk] = [x / A[rk][c] for x in A[rk]]
        for j in range(len(A)):
            if j != rk and A[j][c] != 0: f = A[j][c]; A[j] = [x - f * y for x, y in zip(A[j], A[rk])]
        piv.append(c); rk += 1
    out = []
    for fc in [c for c in range(n) if c not in piv]:
        v = [Fraction(0)] * n; v[fc] = Fraction(1)
        for k, c in enumerate(piv): v[c] = -A[k][fc]
        from math import lcm
        L = 1
        for x in v: L = lcm(L, x.denominator)
        out.append([int(x * L) for x in v])
    return out
def pw(x, e): return pow(x, e % (p - 1), p)
def root(w):
    for q in (1, 2, 4):
        if w[:q] * (4 // q) == w: return w[:q]
weight = lambda w: tuple(root(w).count(i) for i in range(4))
words = list(itertools.product(range(4), repeat=4))
bad = 0; nper2 = 0; negc = [0, 0]; negr = [0, 0]
random.seed(1)
for st in strata:
    T = {tuple(a) for a in st['T']}; N = st['N']; z = pw(g, (p - 1) // N)
    for trial in range(2):
        s = [random.randrange(2, p) for _ in st['P']]
        eta = [pw(z, st['e'][i]) * eval('1') for i in range(4)]
        for sj, Pj in zip(s, st['P']):
            eta = [eta[i] * pw(sj, Pj[i]) % p for i in range(4)]
        # omega: random coefficient on each orbit with weight in T, propagated by omega[w4 w1 w2 w3] = eta_{w4} omega[w]
        om = {}
        for w in words:
            if weight(w) in T and w not in om:
                c = random.randrange(1, p); cur = w; om[cur] = c
                for _ in range(3):
                    nxt = (cur[3],) + cur[:3]; val = eta[cur[3]] * om[cur] % p
                    if nxt in om: assert om[nxt] == val; break
                    om[nxt] = val; cur = nxt
                nxt = (cur[3],) + cur[:3]; assert om[nxt] == eta[cur[3]] * om[cur] % p   # closes up: eta^a = 1
                if len(set([w[k:] + w[:k] for k in range(4)])) == 2: nper2 += 1
        def twisted(o, et): return all(o.get((w[3],) + w[:3], 0) == et[w[3]] * v % p for w, v in o.items())
        assert twisted(om, eta)
        # t in G_T^0: integer kernel of the differences kappa(a) - kappa(a0)
        kap = [tuple(4 // sum(a) * x for x in a) for a in sorted(T)]
        K = nullspace_int([[x - y for x, y in zip(k, kap[0])] for k in kap[1:]] or [[0] * 4], 4)
        u = [random.randrange(2, p) for _ in K]
        t = [1] * 4
        for uj, Kj in zip(u, K): t = [t[i] * pw(uj, Kj[i]) % p for i in range(4)]
        chi = 1
        for i in range(4): chi = chi * pw(t[i], kap[0][i]) % p
        assert all(om[w] * t[w[0]] * t[w[1]] * t[w[2]] * t[w[3]] % p == chi * om[w] % p for w in om)   # t.omega = chi omega
        pit = [pw(t[i], 4) * inv(chi) % p for i in range(4)]
        etat = [eta[i] * pit[i] % p for i in range(4)]
        omt = {w: v * inv(t[w[1]]) * pw(t[w[2]], -2) * pw(t[w[3]], -3) % p for w, v in om.items()}
        ok1 = twisted(omt, etat)
        # wrong exponents must fail (negative control), unless t is trivial on the support
        omx = {w: v * inv(t[w[1]] * t[w[2]] * t[w[3]]) % p for w, v in om.items()}
        M = lambda o, colf: [[o.get((a, m1, m2, b), 0) * colf(m1, m2) % p for m1 in range(4) for m2 in range(4)] for a in range(4) for b in range(4)]
        Mt = [r for r in M(omt, lambda a, b: 1) if any(r)]
        Rtw = [r for r in M(om, lambda a, b: inv(t[b])) if any(r)]         # (1 (x) t^-1) R
        ok2 = rank(Mt) == rank(Rtw) == rank(Mt + Rtw) == 6 or (rank(Mt) == rank(Rtw) == rank(Mt + Rtw))
        if not (ok1 and ok2): bad += 1; print("FAIL", st["id"], ok1, ok2)
        negc[0] += (not twisted(omx, etat)); negc[1] += 1
        Rw = [r for r in M(om, lambda a, b: t[b]) if any(r)]
        negr[0] += (rank(Mt + Rw) > rank(Mt)); negr[1] += 1
print('p =', p, '; strata checked:', len(strata), 'x 2 points; failures:', bad, '; period-2 orbits seen:', nper2)
print("negative controls: wrong exponents (0,-1,-1,-1) fail", negc, "; (1 (x) t) R differs", negr)
