"""write stageR/<name>.m = stage-C header + template + stage-K tail + stage-R tail (no KS)"""
import os, sys
HOME = os.path.dirname(os.path.abspath(__file__))
tmpl = open(os.path.join(HOME, 'stageC_template.m')).read().rstrip()
assert tmpl.endswith('quit;'); tmpl = tmpl[:-len('quit;')]
kt = open(os.path.join(HOME, 'stageK_tail.m')).read().rstrip()
assert kt.endswith('quit;'); kt = kt[:-len('quit;')]
rt = open(os.path.join(HOME, 'stageR_tail.m')).read()
extra = ''.join(a + '\n' for a in sys.argv[1:])     # e.g. 'RunOnCertified := true;'
os.makedirs(os.path.join(HOME, 'stageR'), exist_ok=True)
n = 0
for f in sorted(os.listdir(os.path.join(HOME, 'stageK'))):
    if not (f.startswith('st') and f.endswith('.m')):
        continue
    src = open(os.path.join(HOME, 'stageK', f)).read()
    head = src.split('// Stage C: one fibre component.')[0]
    open(os.path.join(HOME, 'stageR', f), 'w').write(head + extra + tmpl + kt + rt)
    n += 1
print(n, 'stage-R jobs written')
