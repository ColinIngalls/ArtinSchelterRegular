"""final1122/item8/make_overrides.py -> overrides.json, read by classify/make_paper_data.py (FINAL1122 block).
Collects the exact results of final1122 items 2-5 that change paper_data. Pipeline outputs (status_1024/) are not touched.
Sources: item2/README.md (Ore-degeneration certificates), classify/ug_split/AUDIT.md (item 4 links),
item3/README.md + logs (the 8 unclassified components), item5 (domain certificates at the generic point)."""
import json, glob, re, os
H = os.path.dirname(os.path.abspath(__file__)) + '/..'
ov = {}
# ---- item 3: the 8 unclassified components
ov['components'] = {
 'st096_2211_22': dict(final='DEAD_HILBERT', note='final1122 item3: dim A_3 = 22 at the generic point (gen/st096_2211_22.log)'),
 'st110_2220_6':  dict(final='DEAD_TWO_GENERATOR', note='final1122 item3: >= 2 generic relations in k<x1,x2>, exact on the prime ideal (geom/gen2gen.m2)'),
 'st111_222_19':  dict(final='DEAD_TWO_GENERATOR', note='final1122 item3: k<x2,x3>, exact on the prime ideal (geom/gen2gen.m2)'),
 'st111_222_21':  dict(final='DEAD_TWO_GENERATOR', note='final1122 item3: k<x2,x3>, exact on the prime ideal (geom/gen2gen.m2)'),
 'st095_2211_9':  dict(final='CANDIDATE', family='st095_2211_9'),
 'st096_2211_20': dict(final='CANDIDATE', family='st096_2211_20'),
 'st096_2211_21': dict(final='CANDIDATE', family='st096_2211_21'),
 'st117_222_2':   dict(final='CANDIDATE', family='st117_222_2'),
}
# new families (records in the format of status_1024/candidates.json)
def rec(sid, rank, N, fd, mod, hh2, ks, KS, R, regular, hilb, note):
    return dict(C='CANDIDATE', stratum=sid, rank=rank, N=N, family_dim=fd, moduli=mod, HH2=hh2, KSrank=ks, KS=KS, K='NOT_PBW',
                R=R, regular=regular, closure_of=[], known=[], hilbert_deg=hilb, note=note)
S = {s['id']: s for s in json.load(open(H + '/../classify/strata.json'))}
ov['new_families'] = {
 'st095_2211_9':  rec(95, S[95]['rank'], S[95]['N'], 2, 2, 4, 2, 'NOT_COMPONENT_TANGENT', 'CERTIFIED_REGULAR_BY_ORE', True, 8,
                      'final1122 item3: generic point RATIONAL; Ore + NE; twist test COMPONENT_UP_TO_TWIST (2 seeds); order 2 UNOBSTRUCTED'),
 'st096_2211_20': rec(96, S[96]['rank'], S[96]['N'], 1, 1, 3, 1, 'NOT_COMPONENT_TANGENT', 'CERTIFIED_REGULAR_BY_ORE', True, 8,
                      'final1122 item3: generic point RATIONAL; Ore + NE; COMPONENT_UP_TO_TWIST; order 2 UNOBSTRUCTED'),
 'st096_2211_21': rec(96, S[96]['rank'], S[96]['N'], 1, 1, 3, 1, 'NOT_COMPONENT_TANGENT', 'CERTIFIED_REGULAR_BY_ORE', True, 8,
                      'final1122 item3: as st096_2211_20 (not a plain Galois conjugate of it: item8/gal096.m; stage-I iso test not run)'),
 'st117_222_2':   rec(117, S[117]['rank'], S[117]['N'], 1, 1, 1, 1, 'COMPONENT', 'NOT_PBW_NO_CERTIFICATE', False, 8,
                      'final1122 item3: KS COMPONENT at an exact smooth point (Prop 9.2); Hilbert to degree 8 at a random point mod p; no certificate'),
}
ov['new_maximal'] = ['st117_222_2']
# st120_222_6: maximal up to twist (KS deficit filled by twist directions), no closure link: stays unresolved.
# st095_2211_9, st096_2211_20/21: exact closure links found by stage U / Ug at the generic point
# (final1122/item3/U/stageU/*.log, UCONTAINED / UGCONTAINED lines), see item3/README.md -> resolved, not maximal.
ov['unresolved'] = ['st120_222_6']
# ---- item 2: Ore-degeneration certificates (stageDOM_pt, exact at points; Thm 8.3.1)
ov['family_certificate'] = {f: 'Ore degeneration' for f in ('st120_222_6', 'st120_222_48', 'st117_222_28')}
# ---- item 4: split-piece links (classify/ug_split/AUDIT.md)
ov['extra_parents'] = {'st120_222_30': ['st112_222_8g1', 'st112_222_8g2'],
                       'st120_222_16': ['st112_222_10g1', 'st112_222_10g2'],
                       'st120_222_17': ['st112_222_10g1', 'st112_222_10g2'],
                       # item 3 stage U / Ug (final1122/item3/U/stageU), exact at the generic point
                       'st095_2211_9':  ['st007_111111_2', 'st021_111111_2', 'st090_2211_7'],
                       'st096_2211_20': ['st003_111111_1', 'st003_111111_2', 'st010_111111_2', 'st091_2211_11'],
                       'st096_2211_21': ['st003_111111_1', 'st003_111111_2', 'st010_111111_1', 'st091_2211_10']}
ov['resolved'] = ['st120_222_30', 'st095_2211_9', 'st096_2211_20', 'st096_2211_21']
# ---- item 5: domain certificates at the generic point of the maximal families
dom = {}
for lab, f, t, lam, r in json.load(open(H + '/item5/domgen_summary.json')):
    dom[f] = 'Ore' if t.startswith('ORE_ITSELF') else ('Ore degeneration' if t.startswith('ORE_DEGEN') else '')
for fn in glob.glob(H + '/item5/negen/*.log'):
    for m in re.finditer(r'DOMGENVERDICT (\d+) (\S+) (\S+) NOETHERIAN_DOMAIN', open(fn, errors='replace').read()):
        dom['st%03d_%s_%s' % (int(m.group(1)), m.group(2), m.group(3))] = 'Ore degeneration (normal-element basis)'
skew = set()
for fn in glob.glob(H + '/item5/skew/*.log'):
    for m in re.finditer(r'DOMGENVERDICT (\d+) (\S+) (\S+) NOETHERIAN_DOMAIN_BY_SKEWPOLY', open(fn, errors='replace').read()):
        skew.add('st%03d_%s_%s' % (int(m.group(1)), m.group(2), m.group(3)))
ov['domain'] = {f: (v + ' (skew polynomial)' if f in skew and v else v) for f, v in dom.items()}
json.dump(ov, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'overrides.json'), 'w'), indent=1)
import collections
print(collections.Counter(v for f, v in ov['domain'].items()), len(skew))
