"""(11-28) Remark 13.2.12(1) after the F83 = F84 merge and the F91 certificate: the 1123 values (cc_final_values_1121.json
+ cc_final_values_1123_new.json) minus the dropped duplicates st112_222_8g2/10g2, plus st117_222_2 (F91, Ore on the
normal form; pipeline support from stage B, adapted support = support of W_4 of the printed normal form,
an eta-eigenbasis, lie1128/w4_F91.py).
usage: python3 cc_final_values_1128.py"""
import json, re, csv
src = open('cc_all_values_1121.py').read()
exec(src.split('reach = collections.defaultdict(set)')[0])
name = 'st117_222_2'; sid, combo, ci = 117, [2, 2, 2], 2
z = set([c for c in B[str(sid)]['components'] if c['combo'] == combo and c['comp'] == ci][0]['zero'])
s = P[sid]; nu = tuple((Fr(x, s['N']) + Fr(1, 2)) % 1 for x in s['e'])
L = [('pipeline',) + allvals(sorted({atom(w) for i, w in enumerate(s['words'], 1) if i not in z}), nu)]
words = open('lie1128/w4_F91.out').read().split('SUPPORT ')[1].split()   # lie1128/w4_F91.py: W_4 of the normal form, mod 2 primes
L.append(('adapted',) + allvals(sorted({atom(w) for w in words}), nu))
print(name, [(x[0], x[1], sorted(x[2])) for x in L], sorted(words))
q = min(x[1] for x in L)
allv = json.load(open('cc_final_values_1121.json')); allv.update(json.load(open('cc_final_values_1123_new.json')))
for d in ('st112_222_8g2', 'st112_222_10g2'): del allv[d]
allv[name] = [q, str(sorted(set().union(*[x[2] for x in L if x[1] == q]))[0]), '+'.join(x[0] for x in L if x[1] == q)]
json.dump(allv, open('cc_final_values_1128.json', 'w'), indent=1)
fam = {}
for row in csv.DictReader(open('/home/cingalls/as-regular-project/paper_data/families.csv')):
    for mbr in row['members'].split(): fam[mbr] = row['family']
miss = [n for n in allv if n not in fam]
def count(sel):
    comps = [n for n in allv if sel(allv[n][0])]
    return len(comps), len({fam.get(n, n) for n in comps})
print('not in families.csv:', miss)
print('components', len(allv), 'families', len({fam.get(n, n) for n in allv}))
print('order 1:', count(lambda q: q == 1), ' order <= 2:', count(lambda q: q <= 2), ' order > 2:', count(lambda q: q > 2))
print('order 4:', count(lambda q: q == 4), ' order 8:', count(lambda q: q == 8))
