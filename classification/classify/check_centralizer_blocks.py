"""check_centralizer_blocks.py (2026-11-21): for every stratum whose generic eta has a repeated eigenvalue, check that
each block of the relation matrix (rows and columns = pairs (a,b), strata.json 'blocks', index 4(a-1)+b) is closed
under replacing a letter by any letter with the same generic eigenvalue (same e mod N and same column of P).
Then every block is (g (x) g)-stable for g in the centraliser C_eta, block ranks are C_eta-invariant, and every
stage-B component is C_eta-stable (C_eta connected).  Also: the Lambda-Jacobian (stage I) vs the moduli (stage C)."""
import json, re, glob
S = json.load(open('strata.json'))
pair = lambda k: ((k-1)//4 + 1, (k-1)%4 + 1)
nrep, bad = 0, []
for s in S:
    N = max(s['N'], 1)
    classes = {}
    for i in range(4): classes.setdefault((s['e'][i] % N, tuple(r[i] for r in s['P'])), []).append(i+1)
    same = {a: c for c in classes.values() if len(c) > 1 for a in c}
    if not same: continue
    nrep += 1
    def closed(idxs):
        P = {pair(k) for k in idxs}
        return all((a2, b2) in P for (a, b) in P for a2 in same.get(a, [a]) for b2 in same.get(b, [b]))
    if not all(closed(r) and closed(c) for r, c in s['blocks']): bad.append(s['id'])
print('strata with a repeated generic eigenvalue:', nrep, '; blocks not closed under the centraliser in:', bad or 'none')
mod = {}
for l in open('status_1024/ck_raw.txt', errors='replace'):
    m = re.search(r'MODULI (\d+) (\S+) (\S+) fibre_dim=\d+ centraliser_dim=(\d+) orbit_dim=\d+ moduli=(-?\d+)', l)
    if m: mod['st%03d_%s_%s' % (int(m.group(1)), m.group(2), m.group(3))] = (int(m.group(4)), int(m.group(5)))
gt = eq = lt = 0
for f in glob.glob('stageI/run_1024/*.log'):
    m = re.search(r'^ILAMBDA (\d+) (\S+) (\S+) rank_Lambda=\d+ jacobian_rank_wrt_Ft_vars=(\d+)', open(f, errors='replace').read(), re.M)
    if not m: continue
    n = 'st%03d_%s_%s' % (int(m.group(1)), m.group(2), m.group(3))
    if n in mod and mod[n][0] > 4:
        j = int(m.group(4)); gt += j > mod[n][1]; eq += j == mod[n][1]; lt += j < mod[n][1]
print('repeated eigenvalues: Lambda-Jacobian > moduli %d, = %d, < %d' % (gt, eq, lt))
