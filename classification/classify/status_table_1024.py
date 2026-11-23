"""status_table_1024.py: as status_table_1017.py (+ stage KM certificates, logs_KM/<n>.s*.exact) with inputs status_1024/ + stageI/run_1024 (adds the 13 stageRC
candidates st117_222_1/28 and 11 st120_222 ones, their RC logs as logs_R, stage I from make_stageI_rc.py).
--- status_table_1017.py: as status_table_1011.py with inputs status_1017/ + stageI/run_1017 (adds the st120 candidates,
their NE/QC/R logs and stage-U logs, KS-at-a-point override for st120_222_46).
--- status_table_1011.py: as status_table_1006.py with inputs status_1011/ + stageI/run_1011, plus:
closure links from logs_U AND logs_U_ub2 (centraliser basis change, 10-07); regularity also from the degree-1
normal element (logs_NE, NEVERDICT) and graded skew Clifford (logs_QC, QCVERDICT) certificates (10-08) and from
known-algebra membership (known/membership logs); RESOLVED = maximal or in the closure (transitively) of a maximal
family (resolved.json).
--- status_table_1006.py: as status_table_1002.py, inputs status_1006/ (ck.txt = 1002 lines + new candidates +
override lines, logs_R/T/U) and stageI/run_1006; components without a stage-I log (st112_222_8g1/10g1: split
header P not primitive; st112_411_10) are their own family / Galois class with no twist data.
--- original docstring: master table of all candidate components (status_1002/): like status_table.py, inputs from
status_1002/ (ck.txt = VERDICT/MODULI/KVERDICT/KSVERDICT lines of stageC + stageK logs, logs_R/,
logs_T/, logs_U/ copied from m2box) and stageI/run_1002 (analyse_stageI.py + twist_analysis.py).
Prints the family counts: all, maximal (KS COMPONENT) over C / up to Galois / + finite twists,
roots (not a continuous twist of a family of another stratum), certified regular, known algebras."""
import json, re, glob, os, collections, itertools, sys
D = 'status_1024'
IDIR = 'stageI/run_1024'
st = {s['id']: s for s in json.load(open('strata.json'))}
rows = {}
for l in open(D + '/ck.txt'):
    f, line = l.split(':', 1)
    n = os.path.basename(f)[:-4]
    r = rows.setdefault(n, {})
    if line.startswith('MODULI'):
        r['moduli'] = int(re.search(r'moduli=(\d+)', line).group(1)); r['family_dim'] = int(re.search(r'family_dim=(\d+)', line).group(1))
    elif line.startswith('VERDICT') and r.get('C') != 'CANDIDATE': r['C'] = line.split()[4]
    elif line.startswith('KVERDICT'): r['K'] = line.split()[4]
    elif line.startswith('KSVERDICT'): r['KS'] = line.split()[4]; r['HH2'] = int(re.search(r'HH2=(\d+)', line).group(1)); r['KSrank'] = int(re.search(r'KSrank=(\d+)', line).group(1))
cands = sorted(l.strip() for l in open(D + '/cands.txt') if l.strip())
for n in cands:
    rows.setdefault(n, {})
    f = os.path.join(D, 'logs_R', n + '.log')
    m = re.search(r'^RVERDICT \S+ \S+ \S+ (\S+)', open(f).read(), re.M) if os.path.exists(f) else None
    rows[n]['R'] = m.group(1) if m else 'NONE'
iso = json.load(open(IDIR + '/iso_classes.json'))
tw = json.load(open(IDIR + '/twists.json'))
def links(sub, tag, withstat):
    out = collections.defaultdict(set)
    for f in glob.glob(os.path.join(D, sub, '*.log')) + (glob.glob(os.path.join(D, 'logs_U_ub2', '*.log')) if sub == 'logs_U' else []):
        A = os.path.basename(f).split('__')[0]
        for m in re.finditer(r'^%s \d+ \S+ \S+ (\S+) (\S+)' % tag, open(f, errors='replace').read(), re.M):
            out[A].add(m.group(1) + (':' + m.group(2) if withstat else ''))
    return {k: sorted(v) for k, v in out.items()}
tlinks = links('logs_T', 'TCONTAINED', True)
ulinks = links('logs_U', 'UCONTAINED', False)
extra = json.load(open('status_0930/extra_certificates.json'))
for f in glob.glob('known/membership/*.log'):
    t = re.sub(r'\s+', ' ', open(f).read()); m = re.search(r'KRESULT (\S+) .*?members_of \[([^\]]*)\]', t)
    if m:
        for c in [x.strip() for x in m.group(2).split(',') if x.strip()]:
            if c in rows: rows[c].setdefault('known', []).append(m.group(1))
old = set(json.load(open('status_1011/candidates.json')))
for n in cands:
    r = rows[n]; sid = int(n[2:5])
    r.update(stratum=sid, rank=st[sid]['rank'], N=st[sid]['N'], family=iso['family'].get(n, n), galois=iso['galois'].get(n, n),
             twist=tw.get(n, {'dimG': None, 'dimG_S': None, 'orbit': None, 'orbit_S': None, 'atoms': 0, 'atoms_twisted': 0, 'twist_target_strata': []}), twist_into=sorted({h.split(':')[0] for h in tlinks.get(n, [])}),
             closure_of=ulinks.get(n, []), new_since_0930=n not in old)
    r.setdefault('KS', 'PENDING'); r.setdefault('HH2', None); r.setdefault('KSrank', None)
    r.setdefault('moduli', None); r.setdefault('family_dim', None); r.setdefault('K', 'NONE')
    r['regular'] = r['R'] in ('CERTIFIED_REGULAR', 'CERTIFIED_REGULAR_BY_ORE', 'CERTIFIED_REGULAR_BY_DEGENERATION') \
        or r.get('K') == 'CERTIFIED_REGULAR'
    for sub, pat in (('logs_NE', r'^NEVERDICT \S+ \S+ \S+ (CERTIFIED\S*)'), ('logs_QC', r'^QCVERDICT \S+ \S+ \S+ (CERTIFIED\S*)')):
        for f in glob.glob(os.path.join(D, sub, n + '.s*.log')):
            mm = re.search(pat, open(f, errors='replace').read(), re.M)
            if mm and not r['regular']: r['regular'] = True; r['R'] = mm.group(1)
    # stage KM (10-24): Koszul complex exact in all degrees at a random point (koszul_exact.py on the KMTIP lines)
    for f in glob.glob(os.path.join(D, 'logs_KM', n + '.s*.exact')):
        if 'KOSZUL_COMPLEX_EXACT' in open(f).read() and not r['regular']: r['regular'] = True; r['R'] = 'CERTIFIED_REGULAR_BY_KOSZUL_COMPLEX'
    if not r['regular'] and r.get('known'):
        r['regular'] = True; r['R'] = 'CERTIFIED_REGULAR_VIA_KNOWN'
    if not r['regular'] and n in extra:
        r['regular'] = True; r['R'] = 'CERTIFIED_REGULAR_VIA_' + extra[n].split(':')[0].upper()
# Galois conjugation preserves the KS verdict: a PENDING component takes it from a conjugate (10-24: st120_222_5
# from st120_222_4, st120_222_22 from st120_222_23, whose RC KS runs hit the 6 h timeout)
for n in cands:
    if rows[n]['KS'] == 'PENDING':
        for m in cands:
            if rows[m]['galois'] == rows[n]['galois'] and rows[m]['KS'] != 'PENDING':
                rows[n].update(KS=rows[m]['KS'], HH2=rows[m]['HH2'], KSrank=rows[m]['KSrank'], KS_via_galois=m); break
json.dump({n: rows[n] for n in cands}, open(D + '/candidates.json', 'w'), indent=1)

fam = collections.defaultdict(list)
for n in cands: fam[rows[n]['family']].append(n)
print(len(cands), 'candidate components,', len(fam), 'families (C),', len({rows[n]['galois'] for n in cands}), 'Galois classes')
bad = [v for v in fam.values() if len({(rows[n]['R'], rows[n]['KS'], rows[n]['moduli'], rows[n]['family_dim']) for n in v}) > 1]
print('inconsistent families:', bad)
famrow = lambda v: rows[v[0]]
# family-level status: KS of any member (members agree unless PENDING)
def famks(v):
    s = {rows[n]['KS'] for n in v} - {'PENDING'}
    return s.pop() if len(s) == 1 else ('PENDING' if not s else 'MIXED')
print('families by KS:', collections.Counter(famks(v) for v in fam.values()))
maxi = {f: v for f, v in fam.items() if famks(v) == 'COMPONENT'}
gal = {rows[f]['galois'] for f in maxi}
# finite automorphism twists (stage I) merge families inside a stratum
par = {}
def find(x):
    while par.setdefault(x, x) != x: x = par[x]
    return x
for n, t, hits in iso['twists']:
    for h in hits:
        par[find(rows[iso['family'][n]]['galois'])] = find(rows[iso['family'][h]]['galois'])
gt = {find(g) for g in gal}
roots = {f for f in maxi if not rows[f]['twist_into']}
print(f'maximal (KS COMPONENT): {len(maxi)} families over C, {len(gal)} up to Galois, {len(gt)} + finite twists')
print(f'  of these, roots (no continuous twist into another stratum): {len(roots)} families, '
      f'{len({rows[f]["galois"] for f in roots})} up to Galois, {len({find(rows[f]["galois"]) for f in roots})} + finite twists')
reg = {f for f in maxi if any(rows[n]['regular'] for n in maxi[f])}
print(f'  certified regular: {len(reg)} / {len(maxi)}')
newf = {f for f in maxi if all(rows[n]['new_since_0930'] for n in maxi[f])}
print(f'  new since 10-06: {len(newf)} families, {len({rows[f]["galois"] for f in newf})} up to Galois, '
      f'{len({find(rows[f]["galois"]) for f in newf} - {find(rows[f]["galois"]) for f in maxi if f not in newf})} + finite twists')
known = {f for f in maxi if any(rows[n].get('known') for n in maxi[f])}
print(f'  containing a known algebra: {len(known)} families')
nonc = {f: v for f, v in fam.items() if famks(v) == 'NOT_COMPONENT_TANGENT'}
inclos = {f for f, v in nonc.items() if any(rows[n]['closure_of'] for n in v)}
print(f'non-maximal (KS NOT_COMPONENT): {len(nonc)} families, {len(inclos)} found in the closure of a bigger family '
      f'(stage U); not found: {sorted(set(nonc) - inclos)}')
tw_leave = {f for f in fam if rows[f]['twist']['atoms_twisted'] < rows[f]['twist']['atoms']}
tw_land = {f for f in tw_leave if rows[f]['twist_into']}
print(f'continuous twists leaving the stratum: {len(tw_leave)} families, landing in a candidate family: {len(tw_land)}; '
      f'not landing: {sorted(tw_leave - tw_land)}')
pend = sorted(f for f, v in fam.items() if famks(v) in ('PENDING', 'MIXED'))
print('KS pending families:', pend)
tab = collections.Counter()
for f, v in maxi.items():
    r = famrow(v)
    tab[(r['rank'], 'REG' if f in reg else 'uncert', 'root' if f in roots else 'twisted', 'new' if f in newf else 'old')] += 1
for k, c in sorted(tab.items()): print(' ', k, c)
json.dump({'maximal': sorted(maxi), 'roots': sorted(roots), 'new_since_0930': sorted(newf),
           'uncertified': sorted(set(maxi) - reg), 'known': sorted(known)}, open(D + '/maximal_families.json', 'w'), indent=1)

# resolved: maximal, or (transitively) in the closure of a maximal family; closure links are per component
memfam = lambda n: rows[n]['family']
up = collections.defaultdict(set)
for n in cands:
    for t in rows[n]['closure_of']:
        if t in rows: up[memfam(n)].add(memfam(t))
res = set(maxi)
changed = True
while changed:
    changed = False
    for f in fam:
        if f not in res and up[f] & res: res.add(f); changed = True
unres = sorted(set(fam) - res)
print(f'RESOLVED: {len(res)} / {len(fam)} families ({len(maxi)} maximal + {len(res) - len(maxi)} in the closure of a maximal one)')
print(f'UNRESOLVED ({len(unres)}):', unres)
print(f'  of these with a closure link to an unresolved family:', sorted(f for f in unres if up[f]))
allreg = {f for f, v in fam.items() if any(rows[n]['regular'] for n in v)}
print(f'certified regular families (all): {len(allreg)} / {len(fam)}; uncertified: {sorted(set(fam) - allreg)}')
print(f'uncertified maximal: {sorted(set(maxi) - reg)}')
json.dump({'resolved': sorted(res), 'unresolved': unres, 'uncertified': sorted(set(fam) - allreg)}, open(D + '/resolved.json', 'w'), indent=1)
