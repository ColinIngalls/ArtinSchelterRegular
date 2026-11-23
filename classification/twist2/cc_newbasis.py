"""Reachable minimal nu order in the torus-adapted basis (supports from cc_lie_tail.m NEWSUPPORT lines)."""
import sys, re, json
from fractions import Fraction as Fr
src = open('/home/cingalls/as-regular-project/fromClaude/twist2/cc_minimal_nu.py').read()
exec(src.split('rows = []')[0].replace('B = json.load(open(sys.argv[1]))', 'B = None'))
for line in open(sys.argv[1]):
    m = re.match(r'NEWSUPPORT (\d+) (\d+) (\d+) \[ (.*) \]', line.strip())
    sid, combo, ci, words = int(m.group(1)), m.group(2), m.group(3), m.group(4).split(', ')
    s = P[sid]; nu = [(Fr(x, s['N']) + Fr(1, 2)) % 1 for x in s['e']]
    order = []                               # column order used by cc_lie_tail.m
    for a in range(4):
        if any(nu[b] == nu[a] for b in range(a)): continue
        order += [b for b in range(4) if nu[b] == nu[a]]
    nun = tuple(nu[b] for b in order)
    Snew = sorted({atom(w) for w in words})
    res = analyse(Snew, nun)
    print('st%03d_%s_%s' % (sid, combo, ci), 'order', [b + 1 for b in order], 'support rank', res['rank'],
          'atoms', Snew, '\n    min order', res['mmin'], 'canonical', res['can'], 'classes', res['classes'], res['eig'])
