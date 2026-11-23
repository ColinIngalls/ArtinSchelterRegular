"""Exact combinatorial layer: atoms, lattice closure, closed-set enumeration,
domino elimination, relations, connectivity.

Conventions (match main.tex and the Magma pipeline):
  eta = diag(e1..e4) acts on V; Phi = (eta (x) 1 (x) 1 (x) 1) o sigma with
  sigma(v1 v2 v3 v4) = v4 v1 v2 v3, so Phi(w1 w2 w3 w4) = e_{w4} * (w4 w1 w2 w3).
  A potential is a Phi-fixed vector; its orbit-sum basis vectors are delta_w.
  Relation R_(i,l) = contraction of omega with x_i^* in position 1 and x_l^* in
  position 4; it is spanned by the middle monomials x_{w2} x_{w3}.

General dimension n = AS_DIM (environment variable, default 4): potentials
live in V^{(x)n}, Phi(w1..wn) = e_{wn} * (wn w1 .. w(n-1)), and a relation is
the contraction of omega in every position except 2 and 3, i.e. R_outer with
outer = (w1, w4, .., wn), spanned by the middle monomials x_{w2} x_{w3}.

Pure Python, integers only -- no floats anywhere.
"""
import itertools, os
from math import comb, gcd

DIM = int(os.environ.get('AS_DIM', '4'))
LETTERS = range(1, DIM + 1)
NREL = comb(DIM, 2)              # number of quadratic relations = target rank


def outer_of(u):
    return (u[0],) + tuple(u[3:])


def mid_of(u):
    return (u[1], u[2])


OUTERS = list(itertools.product(LETTERS, repeat=DIM - 2))
MIDS = list(itertools.product(LETTERS, repeat=2))
ROW = {o: n + 1 for n, o in enumerate(OUTERS)}     # 1-based row index of R_outer
COL = {m: n + 1 for n, m in enumerate(MIDS)}       # 1-based column index of x_a x_b

# ---------------------------------------------------------------- atoms
def primitive_root(w):
    n = len(w)
    for p in range(1, n + 1):
        if n % p == 0 and w[:p] * (n // p) == w:
            return w[:p]


def content(u):
    return tuple(sum(1 for x in u if x == v) for v in LETTERS)


# atom = content of the primitive root of a length-DIM word (Phi^p fixes u^(n/p)
# up to eta^content(u)); for DIM = 4 these are the 41 atoms of main.tex
ATOMS = sorted({content(primitive_root(w)) for w in itertools.product(LETTERS, repeat=DIM)})
if DIM == 4:
    assert len(ATOMS) == 41

REFERENCES = {
    'R1': [(1, 1, 1, 1)],
    'R2': [(2, 0, 1, 1), (0, 2, 1, 1)],
    'R3a': [(0, 1, 1, 2), (1, 2, 1, 0), (2, 0, 1, 1)],
    'R3b': [(0, 1, 1, 2), (1, 2, 1, 0), (3, 0, 1, 0)],
} if DIM == 4 else {}
PERMS = list(itertools.permutations(range(DIM)))


def permute(row, p):
    return tuple(row[p[i]] for i in range(DIM))


REF_IMAGES = {name: {frozenset(permute(r, p) for r in rows) for p in PERMS}
              for name, rows in REFERENCES.items()}


def contains_reference(T):
    T = set(T)
    for name, imgs in REF_IMAGES.items():
        if any(img <= T for img in imgs):
            return name
    return None


def canonical(T):
    return min(tuple(sorted(permute(r, p) for r in T)) for p in PERMS)


# ---------------------------------------------------------------- lattices
def hnf(rows):
    """Row-style Hermite normal form of an integer matrix (list of 4-tuples).
    Returns the nonzero rows; two lattices are equal iff their HNFs are equal."""
    A = [list(r) for r in rows]
    out = []
    ncol = len(A[0])
    r0 = 0
    for c in range(ncol):
        # gather rows (from r0 on) and gcd-reduce column c into a single pivot
        piv_rows = [i for i in range(r0, len(A)) if A[i][c] != 0]
        if not piv_rows:
            continue
        # Euclid on column c
        while True:
            nz = [i for i in range(r0, len(A)) if A[i][c] != 0]
            if len(nz) <= 1:
                break
            nz.sort(key=lambda i: abs(A[i][c]))
            p = nz[0]
            for i in nz[1:]:
                q = A[i][c] // A[p][c]
                A[i] = [a - q * b for a, b in zip(A[i], A[p])]
        p = [i for i in range(r0, len(A)) if A[i][c] != 0][0]
        A[r0], A[p] = A[p], A[r0]
        if A[r0][c] < 0:
            A[r0] = [-a for a in A[r0]]
        # reduce entries above the pivot into [0, pivot)
        for i in range(r0):
            q = A[i][c] // A[r0][c]
            A[i] = [a - q * b for a, b in zip(A[i], A[r0])]
        r0 += 1
    return tuple(tuple(r) for r in A[:r0])


def rank(rows):
    return len(hnf(rows)) if rows else 0


def in_lattice(v, H):
    """v in the lattice with HNF rows H (pivots strictly increasing)."""
    v = list(v)
    for row in H:
        c = next(i for i in range(len(v)) if row[i] != 0)
        if v[c] % row[c]:
            return False
        q = v[c] // row[c]
        v = [a - q * b for a, b in zip(v, row)]
    return not any(v)


def closure(T):
    """Z T intersected with ATOMS."""
    if not T:
        return frozenset()
    H = hnf(T)
    return frozenset(a for a in ATOMS if in_lattice(a, H))


def closed_sets_up_to_rank(maxrank):
    """All closed sets of rank <= maxrank (BFS: every closed C is reached by a
    chain closure({a1}) c closure({a1,a2}) c ... c C, all of rank <= rank C)."""
    seen = set()
    frontier = set()
    for a in ATOMS:
        C = closure([a])
        if C not in seen:
            seen.add(C); frontier.add(C)
    while frontier:
        new = set()
        for C in frontier:
            for a in ATOMS:
                if a in C:
                    continue
                if rank(list(C) + [a]) > maxrank:
                    continue
                C2 = closure(list(C) + [a])
                if C2 not in seen:
                    seen.add(C2); new.add(C2)
        frontier = new
    return seen


# ---------------------------------------------------------------- words / deltas
def orbit_words(atom):
    """Orbit representatives contributed by an atom: the lexicographically
    smallest rotation of each Phi-orbit (cyclic class) of length-DIM words
    whose primitive root has content `atom`, sorted.  (DIM = 4: all period-4
    orbits for weight-4 atoms, abab for (1,1,0,0)-type, aaaa for (1,0,0,0).)"""
    p = sum(atom)
    ms = [v for v in LETTERS for _ in range(atom[v - 1])]
    reps = set()
    for u in set(itertools.permutations(ms)):
        if primitive_root(u) != u:
            continue
        w = u * (DIM // p)
        reps.add(min(w[i:] + w[:i] for i in range(DIM)))
    return sorted(reps)


def delta_terms(w):
    """Terms of the orbit sum of w: list of (word, eta-exponent vector).
    Walks Phi DIM times (periodic words get repeated -> scalar multiple,
    which is irrelevant up to scaling the coefficient)."""
    terms = {}
    cur, e = tuple(w), [0] * DIM
    for _ in range(DIM):
        if cur not in terms:
            terms[cur] = tuple(e)
        e = e[:]
        e[cur[-1] - 1] += 1
        cur = (cur[-1],) + cur[:-1]
    return terms


def deltas_for(T):
    return [(atom, w) for atom in sorted(T) for w in orbit_words(atom)]


def outer_contribs(w):
    """(outer, mid) pairs of the distinct words in w's orbit."""
    return [(outer_of(u), mid_of(u)) for u in delta_terms(w)]


def domino(T):
    """Iteratively kill any delta that is the sole contributor (with a single
    term) to some relation R_(i,l): that relation is then a monomial
    c * x_m x_m', impossible in a domain.  Returns surviving (atom, word)."""
    ds = deltas_for(T)
    live = set(range(len(ds)))
    while True:
        by_outer = {}
        for k in live:
            for outer, mid in outer_contribs(ds[k][1]):
                by_outer.setdefault(outer, []).append(k)
        kill = {ks[0] for ks in by_outer.values() if len(ks) == 1}
        if not kill:
            break
        live -= kill
    return [ds[k] for k in sorted(live)]


# ---------------------------------------------------------------- graphs
def cooccurrence_graph(words):
    adj = {i: set() for i in LETTERS}
    for w in words:
        s = set(w)
        for i in s:
            adj[i] |= s - {i}
    return adj


def monomial_graph(words):
    """Caines 4.0.7(i) graph: i -- j (i != j) iff x_i x_j or x_j x_i occurs in
    some relation.  The mid (a,b) of R_(o1,o2) comes from exactly one word
    (o1,a,b,o2), so the monomials occurring are exactly the cyclically
    consecutive pairs of the live words."""
    adj = {i: set() for i in LETTERS}
    for w in words:
        for t in range(DIM):
            a, b = w[t], w[(t + 1) % DIM]
            if a != b:
                adj[a].add(b); adj[b].add(a)
    return adj


def is_connected(adj):
    start = 1
    seen, stack = {start}, [start]
    while stack:
        v = stack.pop()
        for u in adj[v]:
            if u not in seen:
                seen.add(u); stack.append(u)
    return len(seen) == DIM


def min_degree_ok(adj):
    """Caines 4.0.7(i), any dimension: words walking in the complement of the
    monomial graph avoid the support of the relations, so they are independent
    in A; polynomial growth forces the complement to be a matching, i.e. every
    vertex has degree >= DIM - 2."""
    return all(len(adj[i]) >= DIM - 2 for i in adj)


# ---------------------------------------------------------------- relations
def relations(live):
    """R[(i,l)][mid] = list of (coefficient index k, eta-exponent)."""
    R = {}
    for k, (atom, w) in enumerate(live):
        for u, e in delta_terms(w).items():
            R.setdefault(outer_of(u), {}).setdefault(mid_of(u), []).append((k + 1, e))
    return R


def fmt_eta(e):
    parts = []
    for i, x in enumerate(e, start=1):
        if x == 1:
            parts.append(f"e{i}")
        elif x > 1:
            parts.append(f"e{i}^{x}")
    return "*".join(parts)


def fmt_relations(live):
    R = relations(live)
    lines = []
    for outer in sorted(R):
        terms = []
        for mid in sorted(R[outer]):
            coef = " + ".join(f"c{k}" + (("*" + fmt_eta(e)) if any(e) else "")
                              for k, e in R[outer][mid])
            if len(R[outer][mid]) > 1:
                coef = "(" + coef + ")"
            terms.append(f"{coef} x{mid[0]}x{mid[1]}")
        lines.append(f"  R{outer}: " + " + ".join(terms))
    return lines
