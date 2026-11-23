"""(11-21) For every regular candidate: ALL values (up to S4 x Gal) of minimal order in the reachable set, in the pipeline
basis (support from stage B) and, for repeated eigenvalues, in the torus-adapted basis (NEWSUPPORT of cc_lie_tail.m).
The canonical value of cc_minimal_nu.py is one of them.  Output: value -> components reaching it at minimal order."""
import json, sys, re, math, itertools, collections
from fractions import Fraction as Fr
src = open('cc_minimal_nu_1121.py').read()
exec(src.split('rows = []')[0].replace("B = json.load(open(sys.argv[1]))", "B = json.load(open(C + 'status_1024/stageB_summary.json'))"))
from canon import canon
def allvals(S, nu):
    D, U, V = snf([list(a) for a in S]); r = sum(1 for i in range(min(len(D), 4)) if D[i][i]); Vi = inv_unimod(V)
    basis = [Vi[i] for i in range(r)]
    cls = lambda x: tuple(sum(xi * bi for xi, bi in zip(x, b)) % 1 for b in basis)
    c0 = cls(nu); ab = [bar(a) for a in S]; a0 = ab[0]
    M = [[x - y for x, y in zip(a, a0)] for a in ab[1:]] or [[0, 0, 0, 0]]
    Dm, Um, Vm = snf(M); rm = sum(1 for i in range(min(len(Dm), 4)) if Dm[i][i]); gens = []
    for i in range(rm):
        if Dm[i][i] > 1:
            th = [Fr(Vm[j][i], Dm[i][i]) for j in range(4)]; hd = sum(x * y for x, y in zip(th, a0))
            gens.append(cls([(4 * x - hd) % 1 for x in th]))
    seen = {c0}; todo = [c0]
    while todo:
        c = todo.pop()
        for g in gens:
            n = tuple((x + y) % 1 for x, y in zip(c, g))
            if n not in seen: seen.add(n); todo.append(n)
    order = lambda c: math.lcm(1, *[x.denominator for x in c])
    q = min(order(c) for c in seen); best = {c for c in seen if order(c) == q}; vals = set()
    if q > 32: return q, None
    for G in itertools.product(range(q), repeat=4):
        if q > 1 and math.gcd(q, *G) != 1: continue
        if cls([Fr(g, q) for g in G]) in best: vals.add(canon(G, q) if q > 1 else (0, 0, 0, 0))
    return q, vals
reach = collections.defaultdict(set)
for name, v in sorted(cands.items()):
    if not v.get('regular'): continue
    if name in XZERO: sid = int(name[2:5]); z = set(XZERO[name])
    else:
        m = re.match(r'st(\d+)_(\d+)_(\d+)(g\d+)?$', name); sid, combo, ci = int(m.group(1)), [int(c) for c in m.group(2)], int(m.group(3))
        z = set([c for c in B[str(sid)]['components'] if c['combo'] == combo and c['comp'] == ci][0]['zero'])
    s = P[sid]; S = sorted({atom(w) for i, w in enumerate(s['words'], 1) if i not in z})
    nu = tuple((Fr(x, s['N']) + Fr(1, 2)) % 1 for x in s['e'])
    reach[name] = [('pipeline',) + allvals(S, nu)]
for f in ('cc_newbasis_all.txt', 'cc_newbasis_1121.txt'):
    pass
sup = {}
for f in sys.argv[1:]:
    for line in open(f):
        m = re.match(r'NEWSUPPORT (\d+) (\d+) (\S+) \[ (.*) \]', line.strip())
        if m: sup['st%03d_%s_%s' % (int(m.group(1)), m.group(2), m.group(3))] = m.group(4).replace('"', '').split(', ')
for name, words in sup.items():
    if name not in reach: continue
    s = P[int(name[2:5])]; nu = [(Fr(x, s['N']) + Fr(1, 2)) % 1 for x in s['e']]; order = []
    for a in range(4):
        if any(nu[b] == nu[a] for b in range(a)): continue
        order += [b for b in range(4) if nu[b] == nu[a]]
    reach[name].append(('adapted',) + allvals(sorted({atom(w) for w in words}), tuple(nu[b] for b in order)))
out = {}
for n, L in reach.items():
    q = min(x[1] for x in L)          # adapted (bigger torus) can only lower the order
    out[n] = dict(order=q, values=sorted(set().union(*[x[2] for x in L if x[1] == q])), bases=[x[0] for x in L if x[1] == q])
json.dump(out, open('cc_all_values_1121.json', 'w'), indent=0, default=list)
byv = collections.defaultdict(list)
for n, d in out.items():
    for v in d['values']: byv[(d['order'], tuple(v))].append(n)
for k in sorted(byv):
    if k[0] >= 4: print(k, len(byv[k]), sorted(byv[k])[:6])
