"""(11-23) Remark 13.2.12(1) after the 11-22 certificates: minimal-order values (cc_all_values_1121.py, unchanged
code) for the six components certified since status_1024 -- Ore degeneration st120_222_6/48, st117_222_28; Ore +
normal element st095_2211_9, st096_2211_20/21 -- and the recount over all certified components.
usage: python3 cc_final_values_1123.py lie1123/newsupport.txt   (NEWSUPPORT lines of cc_lie_tail.m)"""
import json, sys, re, collections, csv
src = open('cc_all_values_1121.py').read()
exec(src.split('reach = collections.defaultdict(set)')[0])
NEW = ['st120_222_6', 'st120_222_48', 'st117_222_28', 'st095_2211_9', 'st096_2211_20', 'st096_2211_21']
reach = {}
for name in NEW:
    m = re.match(r'st(\d+)_(\d+)_(\d+)$', name); sid, combo, ci = int(m.group(1)), [int(c) for c in m.group(2)], int(m.group(3))
    z = set([c for c in B[str(sid)]['components'] if c['combo'] == combo and c['comp'] == ci][0]['zero'])
    s = P[sid]; S = sorted({atom(w) for i, w in enumerate(s['words'], 1) if i not in z})
    nu = tuple((Fr(x, s['N']) + Fr(1, 2)) % 1 for x in s['e'])
    reach[name] = [('pipeline',) + allvals(S, nu)]
for f in sys.argv[1:]:
    for line in open(f):
        m = re.match(r'NEWSUPPORT (\d+) (\d+) (\S+) \[ (.*) \]', line.strip())
        if not m: continue
        name = 'st%03d_%s_%s' % (int(m.group(1)), m.group(2), m.group(3))
        if name not in reach: continue
        words = m.group(4).replace('"', '').split(', ')
        s = P[int(name[2:5])]; nu = [(Fr(x, s['N']) + Fr(1, 2)) % 1 for x in s['e']]; order = []
        for a in range(4):
            if any(nu[b] == nu[a] for b in range(a)): continue
            order += [b for b in range(4) if nu[b] == nu[a]]
        reach[name].append(('adapted',) + allvals(sorted({atom(w) for w in words}), tuple(nu[b] for b in order)))
new = {}
for n, L in reach.items():
    q = min(x[1] for x in L)
    new[n] = [q, ' '.join(sorted(set().union(*[x[2] for x in L if x[1] == q]))) if False else str(sorted(set().union(*[x[2] for x in L if x[1] == q]))[0]), '+'.join(x[0] for x in L if x[1] == q)]
    print(n, [(x[0], x[1], sorted(x[2])) for x in L])
old = json.load(open('cc_final_values_1121.json'))
allv = dict(old); allv.update(new)
json.dump(new, open('cc_final_values_1123_new.json', 'w'), indent=1)
fam = {}
for row in csv.DictReader(open('/home/cingalls/as-regular-project/paper_data/families.csv')):
    for mbr in row['members'].split():
        fam[mbr] = row['family']
def count(sel):
    comps = [n for n in allv if sel(allv[n][0])]
    return len(comps), len({fam.get(n, n) for n in comps})
print('components', len(allv), 'families', len({fam.get(n, n) for n in allv}))
print('order 1:', count(lambda q: q == 1), ' order <= 2:', count(lambda q: q <= 2), ' order > 2:', count(lambda q: q > 2))
print('order 4:', count(lambda q: q == 4), ' order 8:', count(lambda q: q == 8))
