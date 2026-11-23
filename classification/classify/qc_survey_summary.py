"""qc_survey_summary.py CANDIDATES_JSON QCLINES OUT_JSON: per-candidate stage-QC result (graded skew Clifford in the
pipeline coordinates) from the QCTEST/QCVERDICT lines (grep -h '^QC' stageQC/*.s1.log), summarised by family."""
import json, re, sys
from collections import Counter, defaultdict

cands = json.load(open(sys.argv[1]))
res = {}
for l in open(sys.argv[2]):
    m = re.match(r'^QC(TEST|VERDICT) (\d+) (\S+) (\S+) (.*)$', l.strip())
    if not m:
        continue
    kind, sid, combo, comp, rest = m.groups()
    name = f"st{int(sid):03d}_{combo}_{comp}"
    r = res.setdefault(name, {})
    if kind == 'VERDICT':
        r['verdict'] = rest.split()[0]
    else:
        r['test'] = rest
        if 'not_mu_symmetric' in rest:
            r['mu'] = 'NOT_MU_SYMMETRIC'
        elif 'mu_symmetric' in rest:
            r['mu'] = 'MU_SYMMETRIC'
            nd = re.findall(r'normal_part_dim=(\d)/4', rest)
            r['normal_part'] = max(int(x) for x in nd) if nd else None
        else:
            r['mu'] = rest[:40]

def cls(name):
    r = res.get(name)
    if not r or 'verdict' not in r:
        return 'NO_RESULT'
    if r['verdict'] == 'CERTIFIED_REGULAR_BY_SKEW_CLIFFORD':
        return 'SKEW_CLIFFORD'
    if r.get('mu') == 'MU_SYMMETRIC':
        return f"MU_SYM_normal_part_{r.get('normal_part')}"
    return r.get('mu', r['verdict'])

out = {}
for name in sorted(set(cands) | set(res)):
    c = cands.get(name, {})
    out[name] = {'qc': cls(name), 'family': c.get('family', name), 'galois': c.get('galois'),
                 'maximal': c.get('KS') == 'COMPONENT', 'K': c.get('K'), 'R': c.get('R'),
                 'test': res.get(name, {}).get('test')}
json.dump(out, open(sys.argv[3], 'w'), indent=1)

print('candidates:', Counter(v['qc'] for v in out.values()))
fam = defaultdict(set)
for v in out.values():
    fam[v['family']].add(v['qc'])
famcls = Counter('SKEW_CLIFFORD' if 'SKEW_CLIFFORD' in s else '/'.join(sorted(s)) for s in fam.values())
print('families:', len(fam), famcls)
mx = {v['family'] for v in out.values() if v['maximal']}
print('maximal families:', len(mx), Counter('SKEW_CLIFFORD' if 'SKEW_CLIFFORD' in fam[f] else '/'.join(sorted(fam[f])) for f in mx))
print('maximal skew Clifford:', sorted(f for f in mx if 'SKEW_CLIFFORD' in fam[f]))
print('skew Clifford, not PBW-certified (new certificates):',
      sorted(n for n, v in out.items() if v['qc'] == 'SKEW_CLIFFORD' and v['K'] != 'CERTIFIED_REGULAR'))
