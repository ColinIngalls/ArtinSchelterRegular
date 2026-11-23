"""Enumerate Nakayama strata branches (T, c), filter, and compute the 2-power twist reps.

T  : closed atom set (T = A cap ZT)
c  : character of Lambda^sat / Lambda (Lambda = ZT); branch = generic eta restricting to c
"""
import itertools, math
from functools import reduce

# ---------------- integer linear algebra ----------------
def snf(A):
    """U A V = D with U,V unimodular. A: list of rows. Returns D,U,V."""
    m, n = len(A), len(A[0])
    D = [row[:] for row in A]
    U = [[int(i == j) for j in range(m)] for i in range(m)]
    V = [[int(i == j) for j in range(n)] for i in range(n)]
    def swap_rows(M, i, j): M[i], M[j] = M[j], M[i]
    def swap_cols(M, i, j):
        for r in M: r[i], r[j] = r[j], r[i]
    def add_row(M, src, dst, k):  # row dst += k row src
        M[dst] = [a + k * b for a, b in zip(M[dst], M[src])]
    def add_col(M, src, dst, k):
        for r in M: r[dst] += k * r[src]
    t = 0
    while t < min(m, n):
        # pivot: smallest nonzero |entry| in submatrix
        piv = None
        for i in range(t, m):
            for j in range(t, n):
                if D[i][j] != 0 and (piv is None or abs(D[i][j]) < abs(D[piv[0]][piv[1]])):
                    piv = (i, j)
        if piv is None: break
        i, j = piv
        swap_rows(D, t, i); swap_rows(U, t, i)
        swap_cols(D, t, j); swap_cols(V, t, j)
        done = False
        while not done:
            done = True
            for i in range(t + 1, m):
                q = D[i][t] // D[t][t]
                if q: add_row(D, t, i, -q); add_row(U, t, i, -q)
                if D[i][t] != 0:
                    swap_rows(D, t, i); swap_rows(U, t, i); done = False; break
            if not done: continue
            for j in range(t + 1, n):
                q = D[t][j] // D[t][t]
                if q: add_col(D, t, j, -q); add_col(V, t, j, -q)
                if D[t][j] != 0:
                    swap_cols(D, t, j); swap_cols(V, t, j); done = False; break
            if not done: continue
            # divisibility
            for i in range(t + 1, m):
                for j in range(t + 1, n):
                    if D[i][j] % D[t][t] != 0:
                        add_row(D, i, t, 1); add_row(U, i, t, 1); done = False; break
                if not done: break
        if D[t][t] < 0:
            D[t] = [-x for x in D[t]]; U[t] = [-x for x in U[t]]
        t += 1
    return D, U, V

def inv_unimod(V):
    n = len(V)
    M = [V[i][:] + [int(i == j) for j in range(n)] for i in range(n)]
    # fraction-free Gauss-Jordan with rationals
    from fractions import Fraction
    M = [[Fraction(x) for x in r] for r in M]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        pv = M[c][c]; M[c] = [x / pv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]; M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    R = [[int(x) for x in r[n:]] for r in M]
    return R

def hnf(rows):
    """Row Hermite normal form (as tuple of tuples), removing zero rows."""
    M = [list(r) for r in rows if any(r)]
    if not M: return ()
    n = len(M[0]); r0 = 0
    for c in range(n):
        # gcd-reduce column c among rows r0..
        while True:
            nz = [i for i in range(r0, len(M)) if M[i][c] != 0]
            if not nz: break
            p = min(nz, key=lambda i: abs(M[i][c]))
            M[r0], M[p] = M[p], M[r0]
            changed = False
            for i in range(r0 + 1, len(M)):
                if M[i][c]:
                    q = M[i][c] // M[r0][c]
                    M[i] = [a - q * b for a, b in zip(M[i], M[r0])]
                    if M[i][c]: changed = True
            if not changed: break
        if r0 < len(M) and M[r0][c] != 0:
            if M[r0][c] < 0: M[r0] = [-x for x in M[r0]]
            for i in range(r0):
                q = M[i][c] // M[r0][c]
                M[i] = [a - q * b for a, b in zip(M[i], M[r0])]
            r0 += 1
    return tuple(tuple(r) for r in M[:r0])

def in_lattice(v, H):
    v = list(v)
    for row in H:
        c = next(j for j, x in enumerate(row) if x)
        if v[c] % row[c]: return False
        q = v[c] // row[c]
        v = [a - q * b for a, b in zip(v, row)]
    return not any(v)

# ---------------- words, orbits, atoms ----------------
WORDS = list(itertools.product(range(4), repeat=4))
def cont(u): return tuple(u.count(i) for i in range(4))
def root(w):
    for p in (1, 2, 4):
        if w[:p] * (4 // p) == w: return w[:p]
ATOM_OF_WORD = {w: cont(root(w)) for w in WORDS}
ATOMS = sorted(set(ATOM_OF_WORD.values()))
assert len(ATOMS) == 41

def closure(S):
    H = hnf(S)
    return frozenset(a for a in ATOMS if in_lattice(a, H)), H

# ---------------- enumerate closed sets ----------------
closed = set()
frontier = set()
for a in ATOMS:
    T, _ = closure([a]); frontier.add(T)
while frontier:
    closed |= frontier
    new = set()
    for T in frontier:
        for a in ATOMS:
            if a not in T:
                T2, _ = closure(list(T) + [a])
                if T2 not in closed: new.add(T2)
    frontier = new
print("closed nonempty atom sets:", len(closed))

# ---------------- filters (depend only on T) ----------------
def survives(T, clique):
    alive = {w for w in WORDS if ATOM_OF_WORD[w] in T}
    while True:
        kill = set()
        for w1 in range(4):
            for w4 in range(4):
                ent = [w for w in alive if w[0] == w1 and w[3] == w4]
                if len(ent) == 1:
                    o = ent[0]
                    kill |= {o[k:] + o[:k] for k in range(4)}
        if not kill: break
        alive -= kill
    if not alive: return False
    adj = [set() for _ in range(4)]
    for w in alive:
        pairs = ([(a, b) for a in w for b in w] if clique
                 else [(w[k], w[(k + 1) % 4]) for k in range(4)])
        for a, b in pairs:
            if a != b: adj[a].add(b); adj[b].add(a)
    return all(len(s) >= 2 for s in adj)

# ---------------- branches ----------------
PERMS = list(itertools.permutations(range(4)))
def perm_vec(v, p):  # variable i -> p[i]
    out = [0] * 4
    for i in range(4): out[p[i]] = v[i]
    return tuple(out)

def branches(T):
    Tl = sorted(T)
    D, U, V = snf([list(a) for a in Tl])
    r = sum(1 for i in range(min(len(D), 4)) if D[i][i] != 0)
    d = [D[i][i] for i in range(r)]
    Vinv = inv_unimod(V)
    def wcoords(a):
        return [sum(a[j] * V[j][i] for j in range(4)) for i in range(4)]
    res = []
    for k in itertools.product(*[range(di) for di in d]):
        ok = True
        for a in ATOMS:
            if a in T: continue
            w = wcoords(a)
            if any(w[i] for i in range(r, 4)): continue
            if sum(math.prod([k[i], w[i]]) * (1) * reduce(math.lcm, d, 1) // d[i]
                   for i in range(r)) % reduce(math.lcm, d, 1) == 0:
                ok = False; break
        if not ok: continue
        N = reduce(math.lcm, d, 1)
        a_ = [k[i] * (N // d[i]) for i in range(r)]
        m = N // math.gcd(N, *a_) if r else 1  # order of class
        # torsion representative eta0: exponents mod N on e_j (complement coords set to 0)
        E = [sum(a_[i] * V[j][i] for i in range(r)) % N for j in range(4)]
        # kernel lattice L (v-coords) for canonical comparison up to S4 x Gal
        # L = { w in Z^r x 0 : sum a_i w_i = 0 mod N }
        Dk, Uk, Vk = snf([a_ + [N]])
        gens_w = [[Vk[i][j] for i in range(r)] for j in range(1, r + 1)]
        gens_w = [g + [0] * (4 - r) for g in gens_w]
        gens_v = [[sum(g[i] * Vinv[i][jj] for i in range(4)) for jj in range(4)] for g in gens_w]
        res.append(dict(k=k, d=d, N=N, m=m, E=E, L=hnf(gens_v), r=r))
    return res

def canon_L(L):
    return min(hnf([perm_vec(v, p) for v in L]) for p in PERMS)

results = {}
for clique in (True, False):
    strata = {}
    for T in closed:
        if not survives(T, clique): continue
        for b in branches(T):
            key = canon_L(b["L"])
            strata.setdefault(key, (T, b))
    byrank = {}
    for key, (T, b) in strata.items():
        byrank[b["r"]] = byrank.get(b["r"], 0) + 1
    print("clique" if clique else "adjacent", "connectivity: strata up to S4xGal by rank:",
          dict(sorted(byrank.items())), "total", len(strata))
    results[clique] = strata

import pickle
pickle.dump(results, open("strata.pkl", "wb"))
