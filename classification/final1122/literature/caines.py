#!/usr/bin/env python3
"""Handoff item 1: Caines [Ca05, Prop 4.0.10 and pp. 45-47] vs our strata.  EXACT (integer/Fraction arithmetic).
Caines' Q = eta^{-1} (conv_check.py); his values are given as Q and converted (e -> -e, P -> -P).
Output: caines.out (also read by ANSWERS_literature.md)."""
import sys, csv, os, collections
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eta_lib import *

PD = os.path.expanduser('~/git/ArtinSchelterRegular/classification/paper_data')
SC = {r['stratum']: r for r in csv.DictReader(open(PD + '/strata.csv'))}
FAM = collections.defaultdict(list)
for r in csv.DictReader(open(PD + '/families.csv')): FAM[r['stratum']].append(r)
SID = {str(s['id']): s for s in STRATA}
ST = {'COMPLETE': 'completed', 'COMPLETE_UNCERTIFIED': 'in U', 'EXCLUDED': 'in E'}

def fams(sid):
    L = FAM.get(str(sid), [])
    cert = [r for r in L if r['certificate']]
    mx = [r['label'] + ('' if r['certificate'] else '(uncert)') for r in L if r['maximal'] == 'True']
    return '%d candidate fam, %d certified, maximal %s' % (len(L), len(cert), ' '.join(mx) or '-')

def desc(sid):
    sid = str(sid); s = SID[sid]; c = SC[sid]
    return 'st%03d [%s, rank %s, N=%s e=%s P=%s]: %s' % (int(sid), ST[c['status']], s['rank'], s['N'], s['e'], s['P'], fams(sid))

def Q(n, ks): return [F(k, n) for k in ks]          # zeta_n^k  -> log k/n
def inv(e): return [-x for x in e]
def show(e): return '(' + ', '.join('%s' % x for x in e) + ')'

out = []
def pr(*a): out.append(' '.join(str(x) for x in a)); print(*a, flush=True)

EXCL = [('z24,z24^9,z24^13,z24^21', Q(24, [1, 9, 13, 21])), ('z24,z24^13,z24^17,z24^21', Q(24, [1, 13, 17, 21])),
        ('z16,z16^5,z16^13,z16^15', Q(16, [1, 5, 13, 15])), ('z12,z12^3,z12^5,z12^11', Q(12, [1, 3, 5, 11])),
        ('z8,z8^2,z8^3,z8^7', Q(8, [1, 2, 3, 7]))]
DISC = [('1,1,z3,z3', Q(3, [0, 0, 1, 1])), ('1,z5,z5^2,z5^4', Q(5, [0, 1, 2, 4])), ('1,1,z6^2,z6^5', Q(6, [0, 0, 2, 5])),
        ('z6,z6^3,z6^3,z6^5', Q(6, [1, 3, 3, 5])), ('z6,z6,z6^3,z6^3', Q(6, [1, 1, 3, 3])),
        ('z6^2,z6^2,z6^3,z6^3', Q(6, [2, 2, 3, 3])), ('z10,z10^5,z10^7,z10^9', Q(10, [1, 5, 7, 9])),
        ('z12,z12,z12^9,z12^9', Q(12, [1, 1, 9, 9])), ('z12,z12^3,z12^3,z12^7', Q(12, [1, 3, 3, 7])),
        ('z20,z20^5,z20^9,z20^17', Q(20, [1, 5, 9, 17]))]
PARA = [('d, z3 d, z3^2 d, z3^2/d^3', Q(3, [0, 1, 2, 2]), [[1, 1, 1, -3]]),
        ('d, -d, i d, 1/d^3', Q(4, [0, 2, 1, 0]), [[1, 1, 1, -3]]),
        ('d, d, -d, 1/d^3', Q(2, [0, 0, 1, 0]), [[1, 1, 1, -3]]),
        ('c, -c, d, 1/(c^2 d)', Q(2, [0, 1, 0, 0]), [[1, 1, 0, -2], [0, 0, 1, -1]]),
        ('b, c, d, 1/(bcd)', Q(1, [0, 0, 0, 0]), [[1, 0, 0, -1], [0, 1, 0, -1], [0, 0, 1, -1]])]

def point_report(name, q):
    e = inv(q)
    S = S_of(e, [])
    h = locate(e, []); hq = locate(q, [])
    pr('Q = (%s)   eta = Q^-1 = exp 2 pi i %s   |S(eta)| = %d' % (name, show([frac(x) for x in e]), len(S)))
    assert h == {k: hq[k] for k in h} or set(h) == set(hq)
    if not h: pr('   S(eta) is not one of the 136 strata: fibre EMPTY (killed by L1/L2, Prop 4.2.2)')
    for sid in h: pr('   stratum of eta (= stratum of Q):', desc(sid))
    # strata with T strictly smaller whose closed branch coset passes through eta
    thr = []
    for st in STRATA:
        if st['id'] in h: continue
        if in_closure(e, [], st) and FAM.get(str(st['id'])):
            thr.append(st['id'])
    for sid in thr: pr('   branch closure through eta:', desc(sid))
    if not thr: pr('   no candidate family of another stratum has eta in the closure of its branch')
    return h, thr

pr('=== (a) Caines\' 5 excluded values (pp. 45-47)')
for name, q in EXCL: point_report(name, q)
pr('\n=== (b) Caines\' 10 discrete values (Prop 4.0.10)')
for name, q in DISC: point_report(name, q)
pr('\n=== (b) Caines\' 5 parametric families: generic stratum, and every stratum met by the locus')
for name, q, P in PARA:
    e, Pe = inv(q), [[-x for x in r] for r in P]
    pr('Q = (%s)  dim %d' % (name, len(P)))
    met = collections.OrderedDict()
    for ee, PP, S in sub_loci(e, Pe):
        for sid in locate(ee, PP): met.setdefault(str(sid), []).append(len(PP))
    g = locate(e, Pe); pr('   generic eta:', ', '.join(desc(s) for s in g) or 'no stratum (empty)')
    full = [s for s in met if contained([F(x, int(SID[s]['N'])) for x in SID[s]['ee']], SID[s]['PP'], e, Pe)]
    withf = [s for s in met if FAM.get(str(s))]
    pr('   strata met by the locus: %d (%d contain a whole branch of the stratum); with candidate families: %d'
       % (len(met), len(full), len(withf)))
    for s in withf:
        pr('     %s%s' % ('WHOLE-BRANCH ' if s in full else 'sub-locus    ', desc(s)))

pr('\n=== Ours in his: is the generic eta of each stratum with candidate families on one of his cases?')
loci = [(n, inv(q), []) for n, q in DISC] + [(n, inv(q), [[-x for x in r] for r in P]) for n, q, P in PARA]
notcov = []
for st in STRATA:
    if not FAM.get(str(st['id'])): continue
    e = [F(x, st['Nn']) for x in st['ee']]
    cov = [n for n, ee, PP in loci if contained(e, st['PP'], ee, PP)]
    if not cov: notcov.append(str(st['id']))
    pr('  st%03d %-11s %-48s covered by: %s' % (int(st['id']), ST[SC[str(st['id'])]['status']], fams(str(st['id'])), '; '.join(cov) or 'NONE'))
pr('NOT COVERED:', len(notcov), ' '.join('st%03d' % int(s) for s in notcov))
pr('  of which with a certified family:', ' '.join('st%03d' % int(s) for s in notcov if any(r['certificate'] for r in FAM[s])))
pr('  of which with a maximal family:', ' '.join('st%03d(%s)' % (int(s), ','.join(r['label'] for r in FAM[s] if r['maximal'] == 'True')) for s in notcov if any(r['maximal'] == 'True' for r in FAM[s])))

pr('\n=== det eta on the branches (det = 1 identically <=> branch inside his case (b,c,d,1/(bcd)))')
def det1(st): return sum(st['ee']) % st['Nn'] == 0 and all(sum(r) == 0 for r in st['PP'])
for lab, sel in (('all 136 strata', lambda s: True), ('with candidate families', lambda s: bool(FAM.get(str(s['id'])))),
                 ('with certified families', lambda s: any(r['certificate'] for r in FAM.get(str(s['id']), []))),
                 ('with maximal families', lambda s: any(r['maximal'] == 'True' for r in FAM.get(str(s['id']), [])))):
    L = [s for s in STRATA if sel(s)]
    pr('  %-26s %3d strata, det eta != 1 on %3d: %s' % (lab, len(L), sum(1 for s in L if not det1(s)),
       ' '.join('st%03d' % int(s['id']) for s in L if not det1(s)) if lab != 'all 136 strata' else ''))
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'caines.out'), 'w').write('\n'.join(out) + '\n')
