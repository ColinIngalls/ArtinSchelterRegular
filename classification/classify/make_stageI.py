"""write stageI/<name>.m for every candidate with a stage-K job: stage-C header +
Others (all candidate components of the same stratum, incl. itself) + template + stageI_tail.m"""
import os, re, collections
HOME = os.path.dirname(os.path.abspath(__file__))
tmpl = open(os.path.join(HOME, 'stageC_template.m')).read().rstrip()
assert tmpl.endswith('quit;'); tmpl = tmpl[:-len('quit;')]
tail = open(os.path.join(HOME, 'stageI_tail.m')).read()
os.makedirs(os.path.join(HOME, 'stageI'), exist_ok=True)
heads, gens = {}, {}
for f in sorted(os.listdir(os.path.join(HOME, 'stageK'))):
    if f.startswith('st') and f.endswith('.m'):
        name = f[:-2]
        src = open(os.path.join(HOME, 'stageK', f)).read()
        heads[name] = src.split('// Stage C: one fibre component.')[0]
        gens[name] = re.search(r'^Gens := (\[.*\]);$', heads[name], re.M).group(1)
by = collections.defaultdict(list)
for n in heads:
    by[n[:5]].append(n)
for n, h in heads.items():
    others = ',\n  '.join(f'<"{o}", {gens[o]}>' for o in by[n[:5]])
    open(os.path.join(HOME, 'stageI', n + '.m'), 'w').write(h + f'Others := [*\n  {others} *];\n' + tmpl + tail)
print(len(heads), 'stage-I jobs in', len(by), 'strata')
