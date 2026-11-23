"""Domain filters at the generic support for (n, d): cascade (prefix rows of length d-2) and growth (SCC of the
complement digraph).  Usage: cc_filters_general.py n d  -> strata counts (closed sets x branches, up to S_n x Gal),
or import survives(T)."""
import itertools, sys
def setup(n, d):
    def root(w):
        for p in range(1, d + 1):
            if d % p == 0 and w[:p] * (d // p) == w: return w[:p]
    words = list(itertools.product(range(n), repeat=d))
    aw = {w: tuple(root(w).count(i) for i in range(n)) for w in words}
    return words, aw
def survives(T, n, d, words, aw, mode='scc'):
    alive = {w for w in words if aw[w] in T}
    while True:
        rows = {}
        for w in alive: rows.setdefault(w[:d - 2], []).append(w)
        kill = set()
        for r, ws in rows.items():
            if len(ws) == 1:
                o = ws[0]; kill |= {o[k:] + o[:k] for k in range(d)}
        if not kill: break
        alive -= kill
    if not alive: return False
    occ = {(w[k], w[(k + 1) % d]) for w in alive for k in range(d)}
    if mode == 'deg':      # the dim-4 test: every letter has >= 2 neighbours
        adj = [set() for _ in range(n)]
        for a, b in occ:
            if a != b: adj[a].add(b); adj[b].add(a)
        return all(len(s) >= 2 for s in adj)
    E = [(a, b) for a in range(n) for b in range(n) if (a, b) not in occ]
    # SCCs of the complement digraph (n small: transitive closure)
    reach = [[a == b or (a, b) in set(E) for b in range(n)] for a in range(n)]
    for k in range(n):
        for i in range(n):
            if reach[i][k]:
                for j in range(n):
                    if reach[k][j]: reach[i][j] = True
    comps = {frozenset(j for j in range(n) if reach[i][j] and reach[j][i]) for i in range(n)}
    for C in comps:
        e = sum(1 for a, b in E if a in C and b in C)
        if e > len(C): return False
    return True
if __name__ == '__main__':
    n, d = int(sys.argv[1]), int(sys.argv[2])
    words, aw = setup(n, d)
    src = open('cc_branches_general.py').read()
    exec(src.split("ps = [p")[0].split("n, d = int")[0])
    exec("n, d = %d, %d\n" % (n, d) + src.split("n, d = int(sys.argv[1]), int(sys.argv[2])\n")[1].split("ps = [p")[0])
    for mode in ('deg', 'scc'):
        surv = [T for T in closed if survives(T, n, d, words, aw, mode)]
        print('n=%d d=%d mode=%s: closed sets %d, surviving %d' % (n, d, mode, len(closed), len(surv)))
