"""audit_counts.py (2026-11-29): recount the headline numbers of the paper (v55) from the CSV files of paper_data/ and
check them against summary.json and tex/macros.tex.  Run from the classification/ folder.  Prints one line per
check and AUDIT OK / AUDIT FAILED at the end."""
import csv, json, re, sys, os
D = sys.argv[1] if len(sys.argv) > 1 else 'paper_data'
S = json.load(open(os.path.join(D, 'summary.json')))
M = list(csv.DictReader(open(os.path.join(D, 'maximal_families.csv'))))
F = list(csv.DictReader(open(os.path.join(D, 'families.csv'))))
C = list(csv.DictReader(open(os.path.join(D, 'components.csv'))))
mac = dict(re.findall(r'\\newcommand\{\\(\w+)\}\{([^}]*)\}', open(os.path.join(D, 'tex/macros.tex')).read()))
rel = re.split(r'\n(?=F\d+ )', open(os.path.join(D, 'maximal_relations.txt')).read())[1:]
bad = []
def chk(name, got, want):
    ok = got == want
    print('%-4s %-62s %s%s' % ('ok' if ok else 'FAIL', name, got, '' if ok else '  (expected %s)' % (want,)))
    if not ok: bad.append(name)

lab = [m['label'] for m in M]
chk('maximal families (rows of maximal_families.csv)', len(M), 91)
chk('labels are exactly F1..F91 in order', lab == ['F%d' % i for i in range(1, 92)], True)
chk('maximal family names distinct', len(set(m['family'] for m in M)), 91)
chk('maximal up to Galois (distinct galois_label)', len(set(m['galois_label'] for m in M)), 67)
chk('maximal up to twist (distinct twist_label)', len(set(m['twist_label'] for m in M)), 60)
chk('candidate families (rows of families.csv)', len(F), 437)
chk('families.csv maximal = True', sum(f['maximal'] == 'True' for f in F), 91)
chk('same maximal set in both CSVs', set(f['family'] for f in F if f['maximal'] == 'True') == set(m['family'] for m in M), True)
L = [f for f in F if f['in_closure_of']]
chk('non-maximal families with a closure link', len(L), 345)
chk('  of which over COMPLETE strata', sum(f['stratum_status'] == 'COMPLETE' for f in L), 304)
chk('unresolved families', sorted(f['family'] for f in F if f['maximal'] != 'True' and not f['in_closure_of']), ['st120_222_6'])
chk('Appendix B relation lists (maximal_relations.txt)', len(rel), 91)
chk('Appendix B lists in label order', [b.split()[0] for b in rel] == lab, True)
chk('Appendix B lists with >= 6 relation lines each', [b.split()[0] for b in rel if len([l for l in b.split('\n')[1:] if l.startswith('  ') and 'x' in l]) < 6], [])
ext = [b.split()[0] for b in rel if re.search(r'\b[ra]\^\d.*= 0|z\^2 \+ 1 = 0', b)]
chk('families needing an adjoined root (r, a or z^2+1)', len(ext), 18)
chk('certified regular (certificate non-empty)', sum(bool(m['certificate']) for m in M), 89)
chk('uncertified = F71, F72', [m['label'] for m in M if not m['certificate']], ['F71', 'F72'])
chk('generic noetherian domain (domain non-empty)', sum(bool(m['domain']) for m in M), 80)
chk('  with a skew-polynomial degeneration', sum(m['domain'] == 'Ore (skew polynomial)' for m in M), 38)
OB = ['F45', 'F47', 'F49', 'F51']   # KS COMPONENT through the order-2 obstruction (Prop 9.1.1): nonreduced
chk('smooth generic point (HH2 = KSrank, not obstructed)', sum(m['HH2'] == m['KSrank'] and m['label'] not in OB for m in M), 87)
chk('stage-B components', sum(not c['stageB'].startswith('PIECE_OF') for c in C), 1517)
chk('pieces', sum(c['stageB'].startswith('PIECE_OF') for c in C), 12)
chk('components counting pieces instead of SPLIT parents', len(C) - sum(c['final'].startswith('SPLIT') for c in C), 1527)
chk('candidate components', sum(c['final'] == 'CANDIDATE' for c in C), 462)
chk('no merged pieces (8g2, 10g2) as families', [f['family'] for f in F if re.search(r'_(8|10)g2$', f['family'])], [])
for k, v in [('families', 437), ('maximal', 91), ('maximal_galois', 67), ('maximal_twist', 60), ('maximal_certified', 89),
             ('maximal_domain', 80), ('closure_links', 345), ('candidate_components', 462), ('components_stageB', 1517)]:
    chk('summary.json %s' % k, S[k], v)
for k, v in [('NumMaximal', '91'), ('NumMaximalGal', '67'), ('NumMaximalTwist', '60'), ('NumMaximalCert', '89'),
             ('NumClosureLinks', '345'), ('NumClosureExact', '304'), ('NumMaximalSkewPoly', '38')]:
    chk('macros.tex \\%s' % k, mac.get(k), v)
print('AUDIT OK' if not bad else 'AUDIT FAILED: %d' % len(bad))
