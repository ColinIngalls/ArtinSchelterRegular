"""check_qp_degeneration.py (2026-11-22, v29 review item 1): for each maximal family of Appendix B, search a weight
vector w in {0..WMAX}^4 such that the top-w-weight parts of the relation space (in the printed basis x1..x4) are
x_i x_j - q_ij x_j x_i for all six pairs i<j with q_ij != 0.  Then gr_w A = skew polynomial ring O_q (equal Hilbert
series), so A is a noetherian domain.  Mod-p screen at random points (reuses check_appendix_relations.py's parser)."""
import sys, os, itertools, random, re
sys.argv = [sys.argv[0], '1']
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'check_appendix_relations.py')).read()
src = src[:src.index('fams = []')]
exec(src)
import numpy as np
WMAX = 5
def setup_point(fam):
    global P
    s = STRATA[fam['stratum']]; N = s['N']
    Nz = 4 if 'z^2 + 1 = 0' in fam['notes'] else N
    polys = {}
    for l in fam['notes']:
        m = re.match(r'(r|a)\^?.* = 0$', l)
        if m: polys[m.group(1)] = l[:-4]
        m = re.match(r'(s\d) = (u\d)\^(\d+)$', l)
        if m: polys[m.group(1)] = (m.group(2), int(m.group(3)))
    for p in primes_1_mod(Nz if Nz > 1 else 2, lo=random.randrange(20000, 90000)):
        globals()['P'] = p
        n, qs, q = p - 1, [], 2
        while q * q <= n:
            if n % q == 0: qs.append(q); n //= q
            else: q += 1
        qs = set(qs + ([n] if n > 1 else []))
        g = next(x for x in range(2, p) if all(pow(x, (p - 1) // q, p) != 1 for q in qs))
        zz = F(pow(g, (p - 1) // Nz, p)) if Nz > 1 else F(1)
        env = {'z': zz}; ok = True
        for a in ('r', 'a'):
            if a in polys:
                roots = [x for x in range(p) if eval(lit(polys[a]), {'F': F}, {'z': zz, a: F(x)}).v == 0]
                if not roots: ok = False; break
                env[a] = F(random.choice(roots))
        if ok: break
    text = ' '.join(fam['rels'])
    for x in set(re.findall(r'\b(?!x[1-4]\b)[a-z]\w*', text)) - {'z', 'r', 'a'}: env[x] = F(random.randrange(2, P - 1))
    for sj, val in polys.items():
        if isinstance(val, tuple): env[sj] = env[val[0]] ** val[1]
    for i in range(1, 5): env['x%d' % i] = NC({(i - 1,): 1})
    R = np.zeros((6, 16), dtype=np.int64)
    for i, r in enumerate(fam['rels']):
        for w, c in eval(lit(r), {'F': F}, env).d.items(): R[i, idx(w)] = c
    return R
def initial_space(R, wt):
    cols = sorted(range(16), key=lambda c: -(wt[c // 4] + wt[c % 4]))
    M = R[:, cols].copy() % P; r = 0; rows = []
    for ci, c in enumerate(cols):
        piv = next((i for i in range(r, 6) if M[i, ci]), None)
        if piv is None: continue
        M[[r, piv]] = M[[piv, r]]; M[r] = M[r] * pow(int(M[r, ci]), P - 2, P) % P
        nz = np.nonzero(M[:, ci])[0]; nz = nz[nz != r]
        if len(nz): M[nz] = (M[nz] - np.outer(M[nz, ci], M[r])) % P
        r += 1
    out = []
    for i in range(6):
        row = np.zeros(16, dtype=np.int64); row[cols] = M[i]
        lead = next(c for c in cols if row[c]); top = wt[lead // 4] + wt[lead % 4]
        out.append({c: int(row[c]) for c in range(16) if row[c] and wt[c // 4] + wt[c % 4] == top})
    return out
def is_qp(ini):
    pairs = set()
    for d in ini:
        if len(d) != 2: return False
        (a, b) = sorted(d)
        i, j = a // 4, a % 4
        if i == j or b != j * 4 + i: return False
        pairs.add((min(i, j), max(i, j)))
    return len(pairs) == 6
fams = []
for line in open(ROOT + 'paper_data/maximal_relations.txt'):
    if re.match(r'F\d+ ', line):
        w = line.split(); fams.append(dict(label=w[0], name=w[1], stratum=int(w[3]), notes=[], rels=[], cert=line.split('certificate ')[1].strip()))
    elif line.startswith('  # '): fams[-1]['notes'].append(line[4:].strip())
    elif line.startswith('  ') and fams: fams[-1]['rels'].append(line.strip())
random.seed(20261122)
nok = 0
for f in fams:
    found = []
    Rs = [setup_point(f) for _ in range(2)]
    for wt in itertools.product(range(WMAX + 1), repeat=4):
        if all(is_qp(initial_space(R, wt)) for R in Rs): found.append(wt); break
    nok += bool(found)
    print('%-4s %-18s %-15s %s' % (f['label'], f['name'], f['cert'], found[0] if found else '-'), flush=True)
print('families with a skew-polynomial weight degeneration:', nok, '/', len(fams))
