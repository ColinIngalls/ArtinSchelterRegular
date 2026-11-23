"""Stage A: enumerate every stratum of Nakayama automorphisms.

A stratum = (closed atom set T, branch) with S(eta) = T exactly for the
generic eta of the branch:  eta_i = zeta_N^{e_i} * prod_j s_j^{P_j[i]},
j = 1..DIM-rank(T).  No reference pruning.  Strata whose potentials die under
the monomial cascade (L1) or fail Caines 4.0.7(i) (L2) have EMPTY fibre.
Branches are identified up to Galois (zeta -> zeta^k) x permutations
stabilising T.  Blocks of the relation matrix and the proven duality pairs
(word rotated twice: entry ((o1,o2),(a,b)) <-> ((b,a),(o2,o1)); DIM = 4 only)
are recorded.
Output: strata.json."""
import json, itertools, time
from math import gcd
from atoms import (ATOMS, PERMS, DIM, ROW, COL, outer_of, mid_of, permute, closure, rank,
                   canonical, domino, monomial_graph, min_degree_ok, contains_reference,
                   delta_terms)
from lattice import smith, lcm


def all_closed_classes():
    classes, frontier = set(), set()
    for a in ATOMS:
        C = frozenset(canonical(closure([a])))
        if C not in classes:
            classes.add(C); frontier.add(C)
    while frontier:
        new = set()
        for C in frontier:
            for a in ATOMS:
                if a not in C:
                    C2 = frozenset(canonical(closure(list(C) + [a])))
                    if C2 not in classes:
                        classes.add(C2); new.add(C2)
        frontier = new
    return classes


def branches(T):
    r = rank(T)
    U, D, V = smith([list(a) for a in T])
    diag = [abs(D[j][j]) for j in range(r)]
    N = 1
    for d in diag:
        N = lcm(N, d)
    P = [[V[i][j] for i in range(DIM)] for j in range(r, DIM)]
    out = []
    for ms in itertools.product(*[range(d) for d in diag]):
        e = tuple(sum(ms[j] * (N // diag[j]) * V[i][j] for j in range(r)) % N for i in range(DIM))
        S = frozenset(a for a in ATOMS if all(sum(p[i] * a[i] for i in range(DIM)) == 0 for p in P)
                      and sum(e[i] * a[i] for i in range(DIM)) % N == 0)
        assert set(T) <= S
        out.append((e, S))
    return N, P, out


def coset_key(e, P, N):
    pts = set()
    for ts in itertools.product(range(N), repeat=len(P)):
        pts.add(tuple((e[i] + sum(t * p[i] for t, p in zip(ts, P))) % N for i in range(DIM)))
    lat = frozenset(tuple(x) for x in P)       # free part: compared as a lattice below
    return frozenset(pts)


def blocks_and_pairs(words):
    edges = []
    for k, w in enumerate(words, 1):
        for u, e in delta_terms(w).items():
            edges.append((ROW[outer_of(u)], COL[mid_of(u)], k, e))
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for r_, c_, _, _ in edges:
        parent[find(('r', r_))] = find(('c', c_))
    comps = {}
    for r_, c_, k, e in edges:
        comps.setdefault(find(('r', r_)), []).append((r_, c_, k, e))
    blks = []
    for ent in comps.values():
        blks.append({'rows': sorted({t[0] for t in ent}), 'cols': sorted({t[1] for t in ent})})
    blks.sort(key=lambda b: (-len(b['rows']) * len(b['cols']), b['rows']))
    # duality: row (o1,o2) -> col index of (o2,o1)... entry ((o1,o2),(a,b)) -> ((b,a),(o2,o1))
    if DIM != 4:
        return blks, []
    inv_r = {v: k for k, v in ROW.items()}
    inv_c = {v: k for k, v in COL.items()}
    def dual_rc(r_, c_):
        (o1, o2), (a, b) = inv_r[r_], inv_c[c_]
        return ROW[(b, a)], COL[(o2, o1)]
    where = {}
    for bi, b in enumerate(blks):
        for r_ in b['rows']:
            where[('r', r_)] = bi
    pairs = set()
    for r_, c_, k, e in edges:
        r2, _ = dual_rc(r_, c_)
        i, j = where[('r', r_)], where[('r', r2)]
        if i != j:
            pairs.add((min(i, j) + 1, max(i, j) + 1))
    return blks, sorted(pairs)


def main():
    t0 = time.time()
    classes = all_closed_classes()
    strata, stats = [], {}
    for C in sorted(classes, key=lambda c: (rank(list(c)), len(c), sorted(c))):
        T = sorted(C)
        r = rank(T)
        st = stats.setdefault(r, {'sets': 0, 'empty': 0, 'strata': 0})
        st['sets'] += 1
        live = domino(T)
        words = [w for _, w in live]
        if not words or not min_degree_ok(monomial_graph(words)):
            st['empty'] += 1
            continue
        N, P, brs = branches(T)
        stab = [q for q in PERMS if frozenset(permute(a, q) for a in T) == C]
        units = [k for k in range(1, N + 1) if gcd(k, N) == 1]
        seen, reps = set(), []
        for e, S in brs:
            if S != C:
                continue
            key = coset_key(e, P, N)
            if key in seen:
                continue
            reps.append(e)
            for k in units:
                for q in stab:
                    ee = tuple((k * x) % N for x in permute(e, q))
                    PP = [permute(p, q) for p in P]
                    seen.add(coset_key(ee, PP, N))
        blks, pairs = blocks_and_pairs(words)
        for e in reps:
            st['strata'] += 1
            strata.append({'id': len(strata) + 1, 'rank': r, 'T': [list(a) for a in T],
                           'contains_ref': contains_reference(T), 'N': N, 'e': list(e),
                           'P': P, 'words': [''.join(map(str, w)) for w in words],
                           'NC': len(words), 'blocks': [[b['rows'], b['cols']] for b in blks],
                           'dual_pairs': pairs,
                           'max_block': max(len(b['rows']) * len(b['cols']) for b in blks)})
    strata.sort(key=lambda s: (s['NC'], s['max_block']))
    for i, s in enumerate(strata, 1):
        s['id'] = i
    json.dump(strata, open('strata.json', 'w'), indent=1)
    print(f"{time.time()-t0:.0f}s; per rank: {stats}; total strata {len(strata)}")
    from collections import Counter
    print("NC distribution:", sorted(Counter(s['NC'] for s in strata).items()))


if __name__ == '__main__':
    main()
