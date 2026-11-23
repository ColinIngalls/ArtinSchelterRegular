"""closure_sources.py: classify every stage-U closure link by how it was tested.
  plain  (logs_U/*.log): A's GENERIC point over Ft (exact, no specialisation) vs the exact closure of the target
         component (saturation) -> exact for the whole family A.
  ub2    (logs_U_ub2/*.log, centraliser basis change): tested at a random specialisation of A -> exact only if A is
         rigid (moduli 0: every point of A is one torus orbit), else evidence.
  ug     (logs_Ug/*.log, 11-21, stageUg_tail.m): basis change in the centraliser of eta solved over k(A) (proper ideal) ->
         exact.
STRICT=1 (env): ub2 links count as evidence even for rigid A (i.e. exact needs plain or ug links only).
Then: a family is EXACT-resolved if a chain of exact links leads to a maximal family."""
import csv, glob, os, re, collections
STRICT = os.environ.get('STRICT') == '1'
D = 'classify/status_1024/'
fams = list(csv.DictReader(open('paper_data/families.csv')))
famof = {m: f['family'] for f in fams for m in f['members'].split()}
F = {f['family']: f for f in fams}
links = collections.defaultdict(set)      # family -> {(parent family, kind)}
for sub, kind, tag in (('logs_U', 'plain', 'UCONTAINED'), ('logs_U_ub2', 'ub2', 'UCONTAINED'), ('logs_Ug', 'ug', 'UGCONTAINED')):
    for fn in glob.glob(D + sub + '/*.log'):
        A = os.path.basename(fn).split('__')[0]
        if A not in famof: continue
        for m in re.finditer(r'^%s \d+ \S+ \S+ (\S+) ' % tag, open(fn, errors='replace').read(), re.M):
            B = famof.get(m.group(1), m.group(1))
            ex = kind in ('plain', 'ug') or (kind == 'ub2' and F[famof[A]]['moduli'] == '0' and not STRICT)
            links[famof[A]].add((B, ex))
maxi = {n for n, f in F.items() if f['maximal'] == 'True'}
exact, ev = set(maxi), set(maxi)
ch = True
while ch:
    ch = False
    for n in F:
        for B, ex in links[n]:
            if n not in ev and B in ev: ev.add(n); ch = True
            if n not in exact and ex and B in exact: exact.add(n); ch = True
nonmax = [n for n in F if n not in maxi]

e = [n for n in nonmax if n in exact]; v = [n for n in nonmax if n in ev and n not in exact]; no = [n for n in nonmax if n not in ev]
print('non-maximal', len(nonmax), 'exact', len(e), 'evidence only', len(v), 'none', len(no))
print('evidence-only families:', ' '.join(sorted(v)))
pd = [n for n in e if F[n]['moduli'] != '0']
print('positive-dimensional families now exact:', len(pd))
st = collections.Counter(); 
for n in nonmax:
    k = 'exact' if n in exact else ('evidence' if n in ev else 'none')
    st[(F[n]['stratum_status'], k)] += 1
for k in sorted(st): print(k, st[k])
