"""parse stageI logs -> family classes (relabelling; + Galois), automorphism-twist links"""
import glob, re, json, os, sys, collections
D = sys.argv[1] if len(sys.argv) > 1 else 'stageI/test_0930'
par = {}
def find(x):
    while par.setdefault(x, x) != x:
        par[x] = par[par[x]]; x = par[x]
    return x
def union(a, b): par[find(a)] = find(b)
parG = {}
def findG(x):
    while parG.setdefault(x, x) != x:
        parG[x] = parG[parG[x]]; x = parG[x]
    return x
names, tw, twlinks, lam, notcyc = [], {}, [], {}, []
for f in sorted(glob.glob(D + '/st*.log')):
    n = os.path.basename(f)[:-4]; names.append(n); find(n); findG(n)
    txt = re.sub(r'\s+', ' ', open(f, errors='replace').read())
    for m in re.finditer(r'ISAME \d+ \S+ \S+ (\S+) (st\S+) pi=\[([^\]]*)\] k=(\d+)', txt):
        tag, other, pi, k = m.groups()
        if tag == 'id':
            if k == '1': union(n, other)
            parG[findG(n)] = findG(other)
    m = re.search(r'ITWIST \d+ \S+ \S+ (G [^(]*(?:\(rank L = \d\))?[^I]*)', txt); tw[n] = m.group(1).strip() if m else '?'
    for m in re.finditer(r'ITWISTED \d+ \S+ \S+ t=zeta_(\d+)\^\[([^\]]*)\] (?:eta_ratio=\[[^\]]*\] matches \[([^\]]*)\]|NOT_TWISTED_CYCLIC)', txt):
        e, t, hits = m.groups()
        if hits is None: notcyc.append((n, t)); continue
        twlinks.append((n, 'zeta_%s^[%s]' % (e, t.replace(' ', '')), [h.strip() for h in hits.split(',') if h.strip()]))
    m = re.search(r'ILAMBDA \d+ \S+ \S+ rank_Lambda=(\d+) jacobian_rank_wrt_Ft_vars=(\d+) method=(\S+)', txt)
    lam[n] = m.groups() if m else None
# Galois classes contain relabelling classes
cls = collections.defaultdict(list)
for n in names: cls[find(n)].append(n)
gcls = collections.defaultdict(set)
for n in names: gcls[findG(n)].add(find(n))
print(len(names), 'components ->', len(cls), 'families over C (relabelling) ->', len(gcls), 'over Q (+Galois)')
multi = [sorted(v) for v in cls.values() if len(v) > 1]
print('relabelling classes with >1 component:', len(multi))
for v in sorted(multi): print('  ', v)
gm = [sorted(sorted(cls[r])[0] for r in v) for v in gcls.values() if len(v) > 1]
print('Galois orbits of families with >1 member:', len(gm))
for v in sorted(gm): print('  ', v)
# twist links
tp = {}
def ft(x):
    while tp.setdefault(x, x) != x: x = tp[x]
    return x
for n, t, hits in twlinks:
    for h in hits: tp[ft(find(n))] = ft(find(h))
tcls = collections.defaultdict(set)
for r in cls: tcls[ft(r)].add(r)
print('finite-G twist results:', len(twlinks), 'twists,', sum(1 for x in twlinks if not x[2]), 'land outside this stratum; not twisted-cyclic:', len(notcyc))
print('families after finite automorphism twists (within strata):', len(tcls))
json.dump({'components': names, 'family': {n: find(n) for n in names}, 'galois': {n: findG(n) for n in names},
           'twist_group': tw, 'twists': twlinks, 'lambda': lam}, open(D + '/iso_classes.json', 'w'), indent=1)
