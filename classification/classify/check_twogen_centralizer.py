"""check_twogen_centralizer.py (2026-11-23, v41 review P1 on Lemma 10.1.1): the closed two-generator condition used to
define the locus X of Theorem 6.4 is "for each pair a != b, the rows of M whose support lies in {x_a,x_b}^2 for all c
span a space of dimension <= 1".  It is coordinate-specific.  It is C_eta-invariant if, whenever it is not vacuous
(at least two such rows for the pair), span(x_a, x_b) is C_eta-stable, i.e. {a,b} is a union of classes of letters with
the same generic eigenvalue, and the set of confined row indices is closed under replacing a letter by one
with the same eigenvalue (so the span of those rows is (g x g)-stable).  This script checks that for every stratum whose generic eta has a repeated eigenvalue,
from the structural entries of M (stageB/stNNN.m, Entries = <row, col, orbit, exps>, index 4(a-1)+b)."""
import json, re, itertools
S = json.load(open('strata.json'))
pair = lambda k: ((k - 1) // 4 + 1, (k - 1) % 4 + 1)
nrep, nonvac, bad, badrows = 0, 0, [], []
for s in S:
    N = max(s['N'], 1); classes = {}
    for i in range(4): classes.setdefault((s['e'][i] % N, tuple(r[i] for r in s['P'])), []).append(i + 1)
    cls = {a: set(c) for c in classes.values() for a in c}
    if all(len(c) == 1 for c in classes.values()): continue
    nrep += 1
    txt = open('stageB/st%03d.m' % s['id']).read()
    ent = re.findall(r'<(\d+),(\d+),(\d+),\[', re.search(r'Entries := \[(.*?)\];', txt, re.S).group(1))
    rows = {}
    for r, c, o in ent: rows.setdefault(int(r), set()).add(int(c))
    for a, b in itertools.combinations(range(1, 5), 2):
        U2 = {4 * (x - 1) + y for x in (a, b) for y in (a, b)}
        conf = [r for r, cs in rows.items() if cs <= U2]
        if len(conf) < 2: continue
        nonvac += 1
        if not (cls[a] | cls[b]) <= {a, b}: bad.append((s['id'], (a, b), [pair(r) for r in conf])); continue
        P = {pair(r) for r in conf}       # the confined row indices must be closed under the centraliser too
        if not all((x2, y2) in P for (x, y) in P for x2 in cls[x] for y2 in cls[y]): badrows.append((s['id'], (a, b), sorted(P)))
print('strata with a repeated generic eigenvalue:', nrep)
print('non-vacuous pair conditions (>= 2 confined rows):', nonvac)
print('non-vacuous conditions on a pair that is not a union of eigenvalue classes:', bad or 'none')
print('non-vacuous conditions whose confined rows are not closed under the centraliser:', badrows or 'none')
