"""make_stageI_rc.py LIST: as make_stageI.py, but headers come from stageK/ AND stageRC/ (no-Hilbert K+R jobs of
stage-C timeouts, 10-17), and stage-I jobs are written only for the components named in LIST.  Others = all
candidate components of the same stratum with a stageK or stageRC job (incl. itself)."""
import os, re, sys, collections
HOME = os.path.dirname(os.path.abspath(__file__))
tmpl = open(os.path.join(HOME, 'stageC_template.m')).read().rstrip()
assert tmpl.endswith('quit;'); tmpl = tmpl[:-len('quit;')]
tail = open(os.path.join(HOME, 'stageI_tail.m')).read()
want = [l.strip() for l in open(sys.argv[1]) if l.strip()]
heads, gens = {}, {}
for sub in ('stageK', 'stageRC'):
    for f in sorted(os.listdir(os.path.join(HOME, sub))):
        if f.startswith('st') and f.endswith('.m') and not f.endswith('_KS.m'):
            name = f[:-2]
            if name in heads: continue
            src = open(os.path.join(HOME, sub, f)).read()
            if '// Stage C: one fibre component.' not in src: continue
            heads[name] = src.split('// Stage C: one fibre component.')[0]
            gens[name] = re.search(r'^Gens := (\[.*\]);$', heads[name], re.M).group(1)
by = collections.defaultdict(list)
for n in heads:
    by[n[:5]].append(n)
for n in want:
    others = ',\n  '.join(f'<"{o}", {gens[o]}>' for o in by[n[:5]])
    open(os.path.join(HOME, 'stageI', n + '.m'), 'w').write(heads[n] + f'Others := [*\n  {others} *];\n' + tmpl + tail)
print(len(want), 'stage-I jobs;', {s: len(v) for s, v in by.items() if s in {n[:5] for n in want}}, 'others per stratum')
