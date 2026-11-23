"""master table of the 207 candidate components + family / twist classes (status_0930/)"""
import json, re, glob, os, collections
st = {s['id']: s for s in json.load(open('strata.json'))}
rows = {}
import itertools
for l in itertools.chain(open('status_0930/ck.txt'), open('status_0930/ck_rc.txt')):
    f, line = l.split(':', 1)
    n = os.path.basename(f)[:-4]
    r = rows.setdefault(n, {})
    if line.startswith('MODULI'):
        r['moduli'] = int(re.search(r'moduli=(\d+)', line).group(1)); r['family_dim'] = int(re.search(r'family_dim=(\d+)', line).group(1))
    elif line.startswith('VERDICT') and r.get('C') != 'CANDIDATE': r['C'] = line.split()[4]
    elif line.startswith('KVERDICT'): r['K'] = line.split()[4]
    elif line.startswith('KSVERDICT'): r['KS'] = line.split()[4]; r['HH2'] = int(re.search(r'HH2=(\d+)', line).group(1)); r['KSrank'] = int(re.search(r'KSrank=(\d+)', line).group(1))
cands = sorted(n for n, r in rows.items() if r.get('C') == 'CANDIDATE')
for f in glob.glob('stageR/test_0930/*.log'):
    n = os.path.basename(f)[:-4]; m = re.search(r'^RVERDICT \S+ \S+ \S+ (\S+)', open(f).read(), re.M)
    rows[n]['R'] = m.group(1)
iso = json.load(open('stageI/test_0930/iso_classes.json'))
tw = json.load(open('stageI/test_0930/twists.json'))
links = json.load(open('stageT/test_0930/twist_links.json'))
extra = json.load(open('status_0930/extra_certificates.json'))
for f in glob.glob('known/membership/*.log'):
    t = re.sub(r'\s+', ' ', open(f).read()); m = re.search(r'KRESULT (\S+) .*?members_of \[([^\]]*)\]', t)
    for c in [x.strip() for x in m.group(2).split(',') if x.strip()]: rows[c].setdefault('known', []).append(m.group(1))
for n in cands:
    r = rows[n]; sid = int(n[2:5])
    r.update(stratum=sid, rank=st[sid]['rank'], N=st[sid]['N'], family=iso['family'][n], galois=iso['galois'][n],
             twist=tw[n], twist_into=sorted({h.split(':')[0] for h in links.get(n, [])}))
    r.setdefault('KS', 'PENDING'); r.setdefault('HH2', None); r.setdefault('KSrank', None)
    r['regular'] = r['R'] in ('CERTIFIED_REGULAR', 'CERTIFIED_REGULAR_BY_ORE', 'CERTIFIED_REGULAR_BY_DEGENERATION')
    if not r['regular'] and n in extra:
        r['regular'] = True; r['R'] = 'CERTIFIED_REGULAR_VIA_' + extra[n].split(':')[0].upper()
json.dump({n: rows[n] for n in cands}, open('status_0930/candidates.json', 'w'), indent=1)
fam = collections.defaultdict(list)
for n in cands: fam[rows[n]['family']].append(n)
print(len(cands), 'candidates,', len(fam), 'families (C), ', len({rows[n]['galois'] for n in cands}), 'Galois classes')
# family-level consistency
bad = [v for v in fam.values() if len({(rows[n]['R'], rows[n]['KS'], rows[n]['moduli'], rows[n]['family_dim']) for n in v}) > 1]
print('inconsistent families:', bad)
def famrow(v): return rows[v[0]]
tab = collections.Counter()
for v in fam.values():
    r = famrow(v)
    tab[(r['rank'], 'REG' if r['regular'] else 'uncert', r['KS'][:4], 'root' if not r['twist_into'] else 'twisted')] += 1
for k, c in sorted(tab.items()): print(k, c)
