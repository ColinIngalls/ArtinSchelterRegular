#!/usr/bin/env python3
"""Handoff item 3: overlaps among constructions for the maximal families (lookup in shipped data, exact as the
underlying certificates).  Inputs: paper_data/maximal_families.csv (known, twist_label = Table 5 T-class,
certificate), final1122/item9/domain_certificates.csv (kind, structure).
 a  contains a known algebra of [BILN, BI]
 b  not a, but in the same T-class (Zhang twist / Galois conjugate) as a family in a
 c  generic member IS an Ore extension B'[x; sigma(, delta)] of a regular algebra of dim 3 (lambda = 0)
    c0: delta = 0 (then x is a normal element with A/(x) = B' regular)
 d  regularity certificate NE (degree-1 normal element z, A/(z) regular of dim 3, at one exact point)
 d' generic member has a degree-1 normal element with regular quotient: c0, or a normal-element basis change in
    its domain certificate (generic point)
 e  regularity certificate QC (skew Clifford)
 f  none of a, b, c, d, e"""
import csv, os, collections
B = os.path.expanduser('~/git/ArtinSchelterRegular/classification/')
M = list(csv.DictReader(open(B + 'paper_data/maximal_families.csv')))
DOM = {r['label']: r for r in csv.DictReader(open(B + 'final1122/item9/domain_certificates.csv'))}
known_T = {r['twist_label'] for r in M if r['known']}
rows = []
for r in M:
    L = r['label']; d = DOM.get(L, {})
    f = {}
    f['a'] = bool(r['known'])
    f['b'] = (not f['a']) and r['twist_label'] in known_T
    f['c'] = d.get('kind', '').startswith('Ore extension itself')
    f['c0'] = f['c'] and 'sigma]' in d.get('structure', '')
    f['d'] = r['certificate'] == 'normal'
    f["d'"] = f['c0'] or 'normal-element basis change' in d.get('kind', '')
    f['e'] = r['certificate'] == 'skew Clifford'
    f['f'] = not any(f[k] for k in ('a', 'b', 'c', 'd', 'e'))
    rows.append((L, r, d, f))
out = []
pr = lambda *a: (out.append(' '.join(map(str, a))), print(*a))
keys = ['a', 'b', 'c', 'c0', 'd', "d'", 'e', 'f']
pr('counts:', {k: sum(f[k] for *_, f in rows) for k in keys})
pr('\nexact partition of the %d by the pattern (a, b, c, d, e):' % len(rows))
pat = collections.Counter(''.join(k if f[k] else '.' for k in 'abcde') for *_, f in rows)
for p, n in sorted(pat.items(), key=lambda x: -x[1]):
    pr('  %s  %2d  %s' % (p, n, ' '.join(L for L, r, d, f in rows if ''.join(k if f[k] else '.' for k in 'abcde') == p)))
pr('\nwithout a known algebra (not a): %d' % sum(not f['a'] for *_, f in rows))
na = [(L, r, d, f) for L, r, d, f in rows if not f['a']]
pr('  twists/Galois conjugates of known families (b): %d' % sum(f['b'] for *_, f in na))
pr('  of the rest (not a, not b): %d' % sum(not f['b'] for *_, f in na))
rest = [x for x in na if not x[3]['b']]
pr('    Ore extensions of dim-3 algebras (c): %d (delta = 0: %d)' % (sum(f['c'] for *_, f in rest), sum(f['c0'] for *_, f in rest)))
pr('    not c, NE certificate (d): %d' % sum((not f['c']) and f['d'] for *_, f in rest))
pr('    not c, not d, skew Clifford (e): %d' % sum((not f['c']) and (not f['d']) and f['e'] for *_, f in rest))
pr('    none (f): %d' % sum(f['f'] for *_, f in rest))
pr('\nfamilies in (f):')
for L, r, d, f in rows:
    if f['f']:
        pr('  %-4s %-16s stratum st%03d  T=%-4s G=%-4s dim %s moduli %s  regularity cert: %-14s  domain: %s' % (
            L, r['family'], int(r['stratum']), r['twist_label'], r['galois_label'], r['family_dim'], r['moduli'],
            r['certificate'] or 'UNCERTIFIED', (d.get('kind', '') + ' ' + d.get('weight_or_basis_change', '')).strip() or '-'))
pr('\nNE-certificate families (d), with their domain certificate:')
for L, r, d, f in rows:
    if f['d']:
        pr('  %-4s %-16s c=%s  domain: %s %s' % (L, r['family'], f['c'], d.get('kind', '-'), d.get('weight_or_basis_change', '')))
pr('\nskew Clifford (e):', ' '.join('%s(%s)' % (L, r['family']) for L, r, d, f in rows if f['e']))
pr('T-classes containing a known family: %d; families in them: %d' % (len(known_T), sum(r['twist_label'] in known_T for r in M)))
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'novelty.out'), 'w').write('\n'.join(out) + '\n')
