# python3 build_spec.py -> nf_spec.json : everything needed to print and to certify the normal forms of Appendix B.
#   kind gl2   : eigenbasis of N_a on the 2-dim eta-eigenspace + torus normalisation (gencert.py, cert/*.json)
#   kind torus : four distinct eta-eigenvalues, torus normalisation only (tnf.py, tnf/*.json)
# Coordinates get their final names: s1, s2 (stratum parameters), u1 (s1 = u1^2), lam (eigenvalue of N_a), mu (F92),
# alpha, beta, gamma, delta (torus invariants used as coordinates, in this order).
import json, re, csv
fams = {r['label']: r for r in csv.DictReader(open('/home/cingalls/as-regular-project/paper_data/maximal_families.csv'))}
runs = {l.split()[0]: l.split()[1:] for l in open('final_runs.txt') if l.strip()}
GREEK = ['alpha', 'beta', 'gamma', 'delta']
def rename_map(coords):
    m, g = {}, iter(GREEK)
    for c in coords:
        m[c] = {'s1': 's1', 's2': 's2', 'u': 'u1', 'u1': 'u1', 'lam': 'lam', 'mu': 'mu'}.get(c) or next(g)
    return m
def ren(expr, m):
    return re.sub(r'\bC_(\w+)', lambda mm: 'C_' + m[mm.group(1)], expr)
spec = {}
for lab in runs:
    js = json.load(open('cert/%s.json' % lab))
    log = open('fresh/%s.m.log' % lab).read()
    if '\nFIT' not in log: log = open('batch/F35_a1u.m.log').read()
    fm = '\n'.join(open('fresh/%s.m' % lab).read().split('\n'))
    m = rename_map(js['coords'])
    spec[lab] = dict(kind='gl2', a=int(runs[lab][0]), flags=[] if runs[lab][1] == '-' else [runs[lab][1]],
        pair=eval(re.search(r'^pair := (\[.*\]);', fm, re.M).group(1)),
        Sn=re.search(r'normalisers (\[.*\])', log).group(1), field='\n'.join(fm.split('\n')[:3]),
        free=js['free'], subst=js['subst'], coords=[m[c] for c in js['coords']], defs=js['defs'],
        s_expr={k: (ren(v, m) if v else None) for k, v in js['eta'].items()},
        rows=[[(col, ren(c, m)) for col, c in ent] for ent in js['rows']])
TOR = {'F23': (['u1'], ['u1']), 'F54': (['alpha'], ['Iv(1, 7)']), 'F55': (['alpha'], ['Iv(1, 7)']), 'F71': ([], []), 'F72': ([], [])}
for lab, (co, de) in TOR.items():
    js = json.load(open('tnf/%s.json' % lab)); log = open('tnf/%s.m.log' % lab).read()
    m = {'u': 'u1', 'a': 'alpha'}
    tm = open('tnf/%s.m' % lab).read()
    free = eval(re.search(r'AssignNames\(~F, (\[.*\])\)', tm).group(1))
    spec[lab] = dict(kind='torus', a=None, flags=[], pair=[], Sn=re.search(r'normalisers (\[.*\])', log).group(1),
        field='\n'.join(tm.split('\n')[:2]), free=free, subst={'s1': 'u1^2'} if 'u1' in free else {}, coords=co, defs=de,
        s_expr={'s1': 'C_u1^2'} if lab == 'F23' else {},
        rows=[[(col, re.sub(r'\bC_(\w+)', lambda mm: 'C_' + m[mm.group(1)], c)) for col, c in ent] for ent in js['rows']])
for lab, s in spec.items():
    r = fams[lab]
    branch = [c for c in s['coords'] if c in ('s1', 's2', 'u1')] + (['lam'] if lab in ('F83', 'F84') else [])
    s['branch'] = branch; s['moduli_coords'] = [c for c in s['coords'] if c not in branch]
    s['family_dim'] = int(r['family_dim']); s['moduli'] = int(r['moduli'])
    s['same_as'] = 'F83' if lab == 'F84' else None
    ok = len(s['coords']) == s['family_dim'] and len(s['moduli_coords']) == s['moduli']
    print('%-4s %-5s coords %-28s branch %-12s moduli %-24s dim %d/%d moduli %d/%d %s' % (lab, s['kind'], s['coords'], branch,
          s['moduli_coords'], len(s['coords']), s['family_dim'], len(s['moduli_coords']), s['moduli'], 'OK' if ok else 'MISMATCH'))
json.dump(spec, open('nf_spec.json', 'w'), indent=1)
