"""Compare the dim-4 candidates with the known (Bhatoy-Ingalls) algebras.

Run in ~/scratch/classify/known on m2box after run_known.m.  Reads
  known/run_known.log      KNAK (stratum of the Nakayama) + KX400 per known algebra
  stageD/*.log             INV ... X400 per candidate component
  stageC/*.log             MODULI per candidate component
  state.jsonl              C verdicts,  stageB_summary.json  stratum status
and writes compare.json + compare.txt.

X400 = (primary components of X, of X_red, of Sing X, of (Sing X)_red), each a
list of [dim, degree], computed over the (specialised) field of definition with
i adjoined -- NOT geometric: conjugate components split over bigger fields.
So we compare two ways:
  exact : the four sorted lists agree
  geom  : per list, total degree in each dimension agrees (invariant under
          field extension; coarser)
"""
import ast, glob, json, os, re, collections

HOME = os.path.expanduser('~/scratch/classify')


def parse_magma(txt):
    txt = txt.strip()
    if txt.startswith('zero symmetric part'):
        return 'ZERO'
    return ast.literal_eval(txt.replace('[*', '[').replace('*]', ']'))


def blocks(path, tag):
    """yield (header words, magma value text) for multi-line `tag ... <value> (t s)` records"""
    text = open(path, errors='replace').read()
    for m in re.finditer(rf'^{tag} (.*?) \((?:[0-9.E-]+)s\)$', text, re.S | re.M):
        yield m.group(1)


def x400_key(x):
    if x == 'ZERO':
        return 'ZERO', 'ZERO'
    exact = tuple(tuple(sorted(tuple(c) for c in l)) for l in x)
    geom = []
    for l in x:
        tot = collections.defaultdict(int)
        for d, deg in l:
            tot[d] += deg
        geom.append(tuple(sorted(tot.items(), reverse=True)))
    return exact, tuple(geom)


def fmt_geom(g):
    if g == 'ZERO':
        return 'zero'
    return ' | '.join(','.join(f'd{d}:{t}' for d, t in l) for l in g)


# ---------------------------------------------------------------- known algebras
known = {}
for rec in blocks(os.path.join(HOME, 'known', 'run_known.log'), 'KNAK'):
    m = re.match(r'(\S+) diag=(\w+) trial=(\d) nsat=(\d+) strata=(.*)', rec, re.S)
    name, diag, trial, nsat, st = m.groups()
    ids = [int(a) for a, _ in re.findall(r'<(\d+), (\d+)>', st)]
    k = known.setdefault(name, {'diag': diag == 'true', 'strata': {}, 'nsat': {}})
    k['strata'][int(trial)] = ids
    k['nsat'][int(trial)] = int(nsat)
for rec in blocks(os.path.join(HOME, 'known', 'run_known.log'), 'KX400'):
    name, val = rec.split(' ', 1)
    known.setdefault(name, {'diag': None, 'strata': {}, 'nsat': {}})['x400'] = parse_magma(val)
errors = collections.defaultdict(list)
for line in open(os.path.join(HOME, 'known', 'run_known.log'), errors='replace'):
    if line.startswith('KERR '):
        errors[line.split()[1]].append(line.strip())

# ---------------------------------------------------------------- candidates
state = {}
for line in open(os.path.join(HOME, 'state.jsonl')):
    r = json.loads(line)
    state[r['job']] = r
cands = {}
for job, r in state.items():
    if job.startswith('C/') and r['status'] == 'CANDIDATE':
        name = job[2:]
        sid = int(name[2:5])
        cands[name] = {'stratum': sid}
for path in glob.glob(os.path.join(HOME, 'stageD', 'st*.log')):
    if path.endswith('_H.log'):
        continue
    name = os.path.basename(path)[:-4]
    if name not in cands:
        continue
    for rec in blocks(path, 'INV'):
        m = re.match(r'\d+ \S+ \d+ X400 (.*)', rec, re.S)
        if m and 'ERROR' not in m.group(1)[:10]:
            cands[name]['x400'] = parse_magma(m.group(1))
for name, c in cands.items():
    p = os.path.join(HOME, 'stageC', name + '.log')
    if os.path.exists(p):
        for line in open(p, errors='replace'):
            if line.startswith('MODULI'):
                c['moduli'] = int(re.search(r'moduli=(-?\d+)', line).group(1))
                c['family'] = int(re.search(r'family_dim=(-?\d+)', line).group(1))

ctimeout = collections.defaultdict(list)     # stratum -> stage-C components that timed out
for job, r in state.items():
    if job.startswith('C/') and r['status'] in ('timeout', 'error'):
        ctimeout[int(job[4:7])].append(job[2:])

bsum = json.load(open(os.path.join(HOME, 'stageB_summary.json')))
strata = {s['id']: s for s in json.load(open(os.path.join(HOME, 'strata.json')))}

for d in list(known.values()) + list(cands.values()):
    if 'x400' in d:
        d['exact'], d['geom'] = x400_key(d['x400'])

# ---------------------------------------------------------------- matching
out = []
w = out.append
by_stratum = collections.defaultdict(list)
for name, c in cands.items():
    by_stratum[c['stratum']].append(name)

w('# Known algebras -> stratum of their Nakayama -> candidates with the same X400\n')
summary = collections.Counter()
known_rows = []
for name in sorted(known):
    k = known[name]
    tr = [set(v) for v in k['strata'].values()]
    ids = sorted(set.union(*tr)) if tr else []
    consistent = len(tr) == 2 and tr[0] == tr[1]
    row = {'name': name, 'diag': k['diag'], 'strata': ids, 'consistent': consistent,
           'x400': fmt_geom(k.get('geom', 'n/a')) if 'geom' in k else 'n/a', 'exact': [], 'geom': []}
    for sid in ids:
        for cn in sorted(by_stratum.get(sid, [])):
            c = cands[cn]
            if 'exact' in k and 'exact' in c:
                if c['exact'] == k['exact']:
                    row['exact'].append(cn)
                elif c['geom'] == k['geom']:
                    row['geom'].append(cn)
    if not ids:
        status = 'NO_STRATUM'
    elif all(bsum[str(s)]['status'] != 'DONE' and not by_stratum.get(s) for s in ids):
        status = 'STRATUM_UNFINISHED'
    elif row['exact']:
        status = 'MATCH_EXACT'
    elif row['geom']:
        status = 'MATCH_GEOM'
    elif 'exact' not in k:
        status = 'NO_X400'
    else:
        status = 'NO_MATCH'
        if any(ctimeout.get(s) for s in ids):
            status += '_C_TIMEOUT_IN_STRATUM'
        if not all(bsum[str(s)]['status'] == 'DONE' for s in ids):
            status += '_STRATUM_PARTIAL'
    if not k['diag']:
        status += ' (mu not diagonalisable)'
    row['status'] = status
    summary[status] += 1
    known_rows.append(row)
    w(f"{name:32s} diag={str(k['diag'])[0]} strata={ids}{'' if consistent else ' (trials differ: ' + str(k['strata']) + ')'}"
      f"  {status}\n    X400 geom: {row['x400']}\n"
      f"    exact: {row['exact']}\n    geom only: {row['geom']}\n")
    for e in errors.get(name, []):
        w(f'    {e}\n')

w('\n# Summary (known algebras)\n')
for s, n in summary.most_common():
    w(f'  {n:3d}  {s}\n')

w('\n# Candidates per stratum: X400 classes, and which known algebras share them\n')
cand_summary = collections.Counter()
for sid in sorted(by_stratum):
    names = sorted(by_stratum[sid], key=lambda n: [int(x) if x.isdigit() else x for x in re.split(r'_', n)])
    kn = [r['name'] for r in known_rows if sid in r['strata']]
    w(f"\nst{sid:03d}  T={len(strata[sid]['T'])} atoms  N={strata[sid]['N']}  B={bsum[str(sid)]['status']}"
      f"  candidates={len(names)}  known={kn}"
      f"{'  C-timeouts=' + str(ctimeout[sid]) if ctimeout.get(sid) else ''}\n")
    classes = collections.defaultdict(list)
    for cn in names:
        classes[cands[cn].get('exact', 'n/a')].append(cn)
    for ex, cns in classes.items():
        c0 = cands[cns[0]]
        kx = [r['name'] for r in known_rows if cns[0] in r['exact']]
        kg = [r['name'] for r in known_rows if cns[0] in r['geom']]
        tag = 'KNOWN' if kx else ('KNOWN?' if kg else 'NEW?')
        for cn in cns:
            cand_summary[tag] += 1
        mod = sorted({(cands[c].get('moduli'), cands[c].get('family')) for c in cns})
        w(f"  {tag:7s} {len(cns):2d} comp(s) moduli/family={mod}  X400 {fmt_geom(c0.get('geom', 'n/a')) if 'geom' in c0 else 'n/a'}\n"
          f"          {' '.join(c[6:] for c in cns)}{'   = ' + ', '.join(kx) if kx else ''}{'   ~ ' + ', '.join(kg) if kg else ''}\n")

w('\n# Summary (candidate components)\n')
for s, n in cand_summary.most_common():
    w(f'  {n:3d}  {s}\n')

open(os.path.join(HOME, 'known', 'compare.txt'), 'w').write(''.join(out))
json.dump({'known': known_rows}, open(os.path.join(HOME, 'known', 'compare.json'), 'w'), indent=1, default=str)
print(''.join(out[-12:]))
print('known:', dict(summary))
