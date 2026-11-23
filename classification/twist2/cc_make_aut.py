"""Generate an M2 script checking Aut(A^t) cap C(nu') for every diagonal twist t in G_diag/scalars of a witness
(rank-4 support only: then G_diag/scalars is finite).  Usage: cc_make_aut.py RELS_FILE STAGEB_SUMMARY NAME OUT.m2"""
import json, sys, re, math, itertools
from fractions import Fraction as Fr
sys.path.insert(0, '/home/cingalls/as-regular-project/fromClaude/twist2')
from strata_lib import snf, inv_unimod
relsf, bsum, name, out = sys.argv[1:5]
C = '/home/cingalls/as-regular-project/classify/'
P = {s['id']: s for s in json.load(open(C + 'strata.json'))}
B = json.load(open(bsum))
m = re.match(r'st(\d+)_(\d+)_(\d+)(g\d+)?$', name)
sid, combo, ci = int(m.group(1)), [int(c) for c in m.group(2)], int(m.group(3))
s = P[sid]; N = s['N']
comp = [c for c in B[str(sid)]['components'] if c['combo'] == combo and c['comp'] == ci][0]
def atom(w):
    w = tuple(int(c) - 1 for c in w)
    for p in (1, 2, 4):
        if w[:p] * (4 // p) == w: r = w[:p]; break
    return tuple(r.count(i) for i in range(4))
S = sorted({atom(w) for i, w in enumerate(s['words'], 1) if i not in set(comp['zero'])})
ab = [tuple(x * 4 // sum(a) for x in a) for a in S]; a0 = ab[0]
Mx = [[x - y for x, y in zip(a, a0)] for a in ab[1:]]
Dm, Um, Vm = snf(Mx); rm = sum(1 for i in range(min(len(Dm), 4)) if Dm[i][i])
assert rm == 3, "support rank < 4: G_diag/scalars infinite"
gens = [[Fr(Vm[j][i], Dm[i][i]) for j in range(4)] for i in range(rm) if Dm[i][i] > 1]
def norm(th): return tuple((x - th[3]) % 1 for x in th)
seen = {norm([Fr(0)] * 4)}; todo = list(seen)
while todo:
    th = todo.pop()
    for g in gens:
        n = norm([x + y for x, y in zip(th, g)])
        if n not in seen: seen.add(n); todo.append(n)
twists = sorted(seen)
nu = [(Fr(x, N) + Fr(1, 2)) % 1 for x in s['e']]
def nuprime(th):
    hd = sum(x * y for x, y in zip(th, a0))
    return [(n + 4 * x - hd) % 1 for n, x in zip(nu, th)]
M = math.lcm(N, 2, *[x.denominator for th in twists for x in th])
hdr = ['// %s  N=%d  M=%d  support=%s' % (name, N, M, S),
       'MM := %d;' % M,
       'TW := [ %s ];' % ', '.join('[%s]' % ', '.join('%d' % (x * M) for x in th) for th in twists),
       'NUP := [ %s ];' % ', '.join('[%s]' % ', '.join('%d' % (x * M) for x in nuprime(th)) for th in twists)]
open(out, 'w').write('\n'.join(hdr) + '\n')
print(name, 'twists', len(twists), 'M', M, 'nu primes', [[int(x * M) for x in nuprime(th)] for th in twists])
