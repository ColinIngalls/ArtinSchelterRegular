#!/usr/bin/env python3
"""Emit M2 definitions of the relation matrices (6 x 16, column 4(i-1)+(j-1) <-> x_i x_j) of known algebras in
diagonal form (classify/known/etas/<name>.m), as functions of their parameters.  Cube root p -> symbol p."""
import sys, re
sys.path.insert(0, '..')
from known_dims import parse
ET = '../../../classify/known/etas/'
out = []
for name in sys.argv[1:]:
    rels, params, consts = parse(ET + name + '.m')
    rows = []
    for rel in rels:
        row = ['0'] * 16
        for (a, b), c in rel:
            k = 4 * (a - 1) + (b - 1)
            row[k] = '(' + row[k] + ')+(' + c + ')' if row[k] != '0' else '(' + c + ')'
        rows.append('{' + ','.join(row) + '}')
    out.append('-- %s params %s consts %s' % (name, params, consts))
    out.append('rel%s = (%s) -> matrix{%s};' % (name, ','.join(params), ',\n  '.join(rows)))
print('\n'.join(out))
