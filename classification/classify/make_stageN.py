"""stageN/<name>.m for every candidate (stageK jobs + the certified stage-C timeouts in stageRC)"""
import os, glob
HOME = os.path.dirname(os.path.abspath(__file__))
tmpl = open(os.path.join(HOME, 'stageC_template.m')).read().rstrip()
assert tmpl.endswith('quit;'); tmpl = tmpl[:-len('quit;')]
tail = open(os.path.join(HOME, 'stageN_tail.m')).read()
os.makedirs(os.path.join(HOME, 'stageN'), exist_ok=True)
paths = sorted(glob.glob(os.path.join(HOME, 'stageK', 'st*.m'))) + \
        [os.path.join(HOME, 'stageRC', n + '.m') for n in ('st046_111111_1', 'st056_111111_1', 'st072_2211_1')]
for p in paths:
    head = open(p).read().split('// Stage C: one fibre component.')[0].replace('DoHilbert := true;', 'DoHilbert := false;')
    open(os.path.join(HOME, 'stageN', os.path.basename(p)), 'w').write(head + tmpl + tail)
print(len(paths), 'stage-N jobs')
