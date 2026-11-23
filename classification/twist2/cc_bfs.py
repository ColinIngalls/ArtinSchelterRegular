"""BFS over closed atom sets T = A cap ZT for superpotentials in V^{(x)d}, dim V = n, up to S_n.
Usage: python3 cc_bfs.py n d [time_limit_s].  Prints counts per level and rank, total (with orbit sizes).
Also computes, for each closed set, the exponent of Tors(Z^n/ZT) (bounds every branch order of T)."""
import itertools, math, sys, time
import numpy as np
from strata_lib import hnf, snf
n, d = int(sys.argv[1]), int(sys.argv[2]); tlim = float(sys.argv[3]) if len(sys.argv) > 3 else 1e9
def root(w):
    for p in range(1, d + 1):
        if d % p == 0 and w[:p] * (d // p) == w: return w[:p]
atoms = sorted({tuple(root(w).count(i) for i in range(n)) for w in itertools.product(range(n), repeat=d)})
A = np.array(atoms, dtype=np.int64); NA = len(atoms); aidx = {a: i for i, a in enumerate(atoms)}
perms = list(itertools.permutations(range(n)))
def pv(a, p):
    o = [0] * n
    for i in range(n): o[p[i]] = a[i]
    return tuple(o)
PI = np.array([[aidx[pv(a, p)] for a in atoms] for p in perms], dtype=np.int64)   # P x NA
P = len(perms); rowsP = np.arange(P)[:, None]
print('n=%d d=%d atoms=%d perms=%d' % (n, d, NA, P), flush=True)
def members(H):
    X = A.copy(); ok = np.ones(NA, bool)
    for h in H:
        c = next(j for j, x in enumerate(h) if x)
        ok &= (X[:, c] % h[c] == 0)
        X -= np.outer(X[:, c] // h[c], np.array(h, dtype=np.int64))
    return ok & ~X.any(axis=1)
def canon(mask):
    M = np.zeros((P, NA), bool); M[rowsP, PI] = mask[None, :]
    packed = np.packbits(M, axis=1)
    keys = [r.tobytes() for r in packed]
    return min(keys), len(set(keys))
t0 = time.time()
seen = {}; frontier = []
for i in range(NA):
    H = hnf([atoms[i]]); m = members(H); k, orb = canon(m)
    if k not in seen: seen[k] = (orb, len(H)); frontier.append((m, H))
level = 1; total_closures = 0; stopped = False
print('level 1: %d new (cumulative %d reps)' % (len(frontier), len(seen)), flush=True)
while frontier and not stopped:
    new = []
    for m, H in frontier:
        for i in np.nonzero(~m)[0]:
            H2 = hnf(list(H) + [atoms[i]]); m2 = members(H2); total_closures += 1
            k, orb = canon(m2)
            if k not in seen:
                seen[k] = (orb, len(H2)); new.append((m2, H2))
        if time.time() - t0 > tlim: stopped = True; break
    level += 1
    tot = sum(o for o, r in seen.values())
    print('level %d: %d new (cumulative %d reps, %d sets), %d closures, %.0fs' % (level, len(new), len(seen), tot, total_closures, time.time() - t0), flush=True)
    frontier = new
byrank = {}
for o, r in seen.values(): byrank[r] = byrank.get(r, 0) + 1
print('DONE' if not stopped else 'STOPPED (time limit)', 'reps up to S_n:', len(seen), 'by rank:', dict(sorted(byrank.items())),
      'total closed sets:', sum(o for o, r in seen.values()), '%.0fs' % (time.time() - t0), flush=True)
