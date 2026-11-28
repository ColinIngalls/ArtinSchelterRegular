#!/usr/bin/env python3
"""Certificate-to-claim audit (v42 review, P0 item 2), 2026-11-23.

Run from the `classification/` folder of the release (or with the folder as argv[1]).  Reads only the shipped data
and logs; computes nothing.  For every claim below it finds the log line that carries it and records the field:
  generic  = over the function field of the family (or Q(zeta_N) for strata), exact
  point    = at an explicit exact point
  mod p    = screen over a finite field (evidence, not proof)
Claims:
  A. the 92 maximal families: one maximality (KS component) certificate each
     (expected 81 generic + 6 exact point incl. F92 + 1 Galois conjugate + 4 obstructed rigid);
  B. the 89 certified maximal families: the regularity certificate named in maximal_families.csv;
  C. the 346 exact closure links: each non-maximal resolved family has a UCONTAINED/UGCONTAINED line into a member
     of a parent named in families.csv, and the parent is itself maximal or resolved;
  D. the 92 Appendix B relation-space checks (EXACTCHECK ... OK);
  E. the 8 order-2 obstruction certificates and the F92 entry of MANIFEST.md;
  F. the 79 generic noetherian-domain certificates (listed in final1122/item9/domain_certificates.md).
Writes audit_manifest.md and audit_manifest.json next to this script (or argv[2]).
"""
import csv, glob, json, os, re, sys, collections

ROOT = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else '.')
OUTD = os.path.abspath(sys.argv[2] if len(sys.argv) > 2 else os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
P = 'paper_data'
fam = {r['family']: r for r in csv.DictReader(open(f'{P}/families.csv'))}
mx = list(csv.DictReader(open(f'{P}/maximal_families.csv')))
summ = json.load(open(f'{P}/summary.json'))
mem = {f: r['members'].split() for f, r in fam.items()}
comp2fam = {c: f for f, cs in mem.items() for c in cs}
problems = []


def cid(s, c, k):
    return 'st%03d_%s_%s' % (int(s), c, k)


# ---------------------------------------------------------------- index all verdict lines in all logs
LINE = re.compile(r'^(KSVERDICT|KSPVERDICT|KVERDICT|RVERDICT|NEVERDICT|QCVERDICT|KMVERDICT|EXACTCHECK|UCONTAINED|UGCONTAINED|UGSCONTAINED)'
                  r' (\d+) (\S+) (\S+) (.*)$', re.M)
OB2 = re.compile(r'^OB2DIMS (\d+) (\S+) (\S+) dimZ=(\d+) dimB=(\d+) KSrank=(-?\d+)', re.M)
idx = collections.defaultdict(list)     # (tag, component) -> [(rest, file)]
ob2 = collections.defaultdict(list)
logs = [f for f in glob.glob('classify/**/*.log', recursive=True) + glob.glob('final1122/**/*.log', recursive=True)]
for f in logs:
    t = open(f, errors='replace').read()
    for m in LINE.finditer(t):
        idx[(m.group(1), cid(m.group(2), m.group(3), m.group(4)))].append((m.group(5), f))
    for m in OB2.finditer(t):
        ob2[cid(*m.groups()[:3])].append((('',) + m.groups()[3:], f))


def first(tag, comps, pred, prefer=()):
    """first (component, rest, file) with tag among comps satisfying pred; files under `prefer` dirs first."""
    hits = [(c, r, f) for c in comps for (r, f) in idx.get((tag, c), []) if pred(r)]
    hits.sort(key=lambda h: (not any(h[2].startswith(p) for p in prefer), 'status_1024' in h[2], h[2]))
    return hits[0] if hits else None


# ---------------------------------------------------------------- A. maximality
A = []
obcert = open('classify/obcert/verify.log').read()
for r in mx:
    L, f, ms = r['label'], r['family'], r['members'].split()
    h = first('KSVERDICT', ms, lambda s: s.split()[0] == 'COMPONENT', ('classify/stageK', 'classify/stageRC'))
    if h and 'ks_crosscheck' not in h[2]:
        A.append((L, f, 'generic', 'KSVERDICT COMPONENT', h[2]))
        continue
    h = first('KSPVERDICT', ms, lambda s: s.split()[0] == 'COMPONENT', ('classify/stageKSp',))
    if h:
        A.append((L, f, 'point', 'KSPVERDICT COMPONENT', h[2]))
        continue
    o = [(g, fl) for c in ms for (g, fl) in ob2.get(c, [])
         if int(g[1]) == int(g[2]) + int(g[3]) and fl.startswith('final1122/item3/genjobs')]
    if o:
        A.append((L, f, 'point', 'OB2DIMS dimZ=%s = dimB %s + KSrank %s (%d seeds)' % (o[0][0][1], o[0][0][2], o[0][0][3], len(o)),
                  ', '.join(sorted({fl for _, fl in o}))))
        continue
    if re.search(r'^VERIFIED.*%s_s' % L, obcert, re.M) or len(re.findall(r'%s_s\d' % L, obcert)) >= 2:
        n = len(re.findall(r'^VERIFIED', obcert, re.M))
        A.append((L, f, 'point', 'order-2 obstruction (Prop 9.1.1), rigid', 'classify/obcert/verify.log'))
        continue
    conj = [x for x in mx if x['galois_label'] == r['galois_label'] and x['label'] != L]
    if conj and any(a[0] == conj[0]['label'] and a[2] != 'via Galois conjugate' for a in A):
        A.append((L, f, 'via Galois conjugate', 'Galois conjugate of ' + conj[0]['label'], '(%s)' % conj[0]['family']))
        continue
    A.append((L, f, 'MISSING', '', ''))
# second pass for conjugates whose partner came later in the list
for i, a in enumerate(A):
    if a[2] == 'MISSING':
        r = mx[i]
        conj = [x for x in mx if x['galois_label'] == r['galois_label'] and x['label'] != a[0]]
        if conj and any(b[0] == conj[0]['label'] and b[2] in ('generic', 'point') for b in A):
            A[i] = (a[0], a[1], 'via Galois conjugate', 'Galois conjugate of ' + conj[0]['label'], '(%s)' % conj[0]['family'])
for a in A:
    if a[2] == 'MISSING':
        problems.append('A: no maximality certificate found for %s %s' % a[:2])
cntA = collections.Counter(a[2] for a in A)
obsA = sum(1 for a in A if 'obstruction' in a[3])
expA = dict(generic=81, point=10, via_conj=1)   # point = F83-F87 (5) + F92 + F45/47/49/51 (4)

# ---------------------------------------------------------------- B. regularity
CERT = {'QGB': ('KVERDICT', lambda s: s.split()[0] == 'CERTIFIED_REGULAR', 'generic'),
        'Ore': ('RVERDICT', lambda s: s.split()[0] == 'CERTIFIED_REGULAR_BY_ORE', 'generic'),
        'normal': ('NEVERDICT', lambda s: s.split()[0] == 'CERTIFIED_REGULAR_BY_NORMAL', 'point'),
        'skew Clifford': ('QCVERDICT', lambda s: s.split()[0] == 'CERTIFIED_REGULAR_BY_SKEW_CLIFFORD', 'point'),
        'Koszul complex': ('KMVERDICT', lambda s: s.split()[0] == 'FINITE_GB', 'point'),
        'known': ('RVERDICT', lambda s: 'KNOWN' in s.split()[0], 'generic')}
B = []
known_lines = {}
for f in glob.glob('classify/known/membership/*.log'):
    t = re.sub(r'\s+', ' ', open(f, errors='replace').read())
    for m in re.finditer(r'KRESULT (\S+) .*?members_of \[([^\]]*)\]', t):
        for c in [x.strip() for x in m.group(2).split(',') if x.strip()]:
            known_lines.setdefault(c, []).append((m.group(1), f))
for r in mx:
    L, f, c = r['label'], r['family'], r['certificate']
    if not c:
        B.append((L, f, 'uncertified', '', ''))
        continue
    ms = r['members'].split()
    tag, pred, field = CERT[c]
    h = first(tag, ms, pred)
    if c == 'known':
        kl = [(k, fl) for m_ in ms for (k, fl) in known_lines.get(m_, [])]
        if kl:
            B.append((L, f, 'generic', 'known: KRESULT %s (+ literature)' % kl[0][0], kl[0][1]))
        else:
            B.append((L, f, 'MISSING', c, ''))
        continue
    if not h:
        B.append((L, f, 'MISSING', c, ''))
        continue
    fld = field or ('point' if ('_pt' in h[2] or '.pt' in h[2] or 'seed' in h[1]) else 'generic')
    B.append((L, f, fld, '%s %s' % (tag, h[1].split()[0]), h[2]))
for b in B:
    if b[2] == 'MISSING':
        problems.append('B: no %s certificate line found for %s %s' % (b[3], b[0], b[1]))
cntB = collections.Counter(b[2] for b in B)

# ---------------------------------------------------------------- C. closure links
ov = json.load(open('final1122/item8/overrides.json'))
C = []
for f, r in sorted(fam.items()):
    if r['maximal'] == 'True' or r['resolved'] != 'True':
        continue
    parents = r['in_closure_of'].split()
    got = None
    for p in parents:
        tg = set(mem.get(p, [p]))
        for tag in ('UCONTAINED', 'UGCONTAINED', 'UGSCONTAINED'):
            for n in mem[f]:
                for rest, fl in idx.get((tag, n), []):
                    if rest.split()[0] in tg:
                        got = got or (p, n, tag, rest.split()[0], fl)
    pres = [p for p in parents if p in fam and (fam[p]['maximal'] == 'True' or fam[p]['resolved'] == 'True')]
    if got:
        C.append((f, got[0], got[2], got[4], 'generic', bool(pres)))
    else:
        C.append((f, ' '.join(parents), 'MISSING', '', '', bool(pres)))
        problems.append('C: no UCONTAINED/UGCONTAINED/UGSCONTAINED line for %s into %s' % (f, parents))
    if not pres:
        problems.append('C: no parent of %s is maximal or resolved' % f)
cntC = collections.Counter(c[2] for c in C)

# ---------------------------------------------------------------- D. Appendix B exact check
D = []
for r in mx:
    h = first('EXACTCHECK', r['members'].split(), lambda s: s.endswith('OK'), ('classify/relcheck',))
    D.append((r['label'], r['family'], 'generic' if h else 'MISSING', h[1] if h else '', h[2] if h else ''))
    if not h:
        problems.append('D: no EXACTCHECK OK for %s' % r['label'])
exact_out = open(f'{P}/check_appendix_relations_exact.out').read() if os.path.exists(f'{P}/check_appendix_relations_exact.out') else ''

# ---------------------------------------------------------------- E. obstruction certificates, F92
nver = len(re.findall(r'^VERIFIED', obcert, re.M))
man = open('MANIFEST.md').read()
f92files = ['final1122/item3/genjobs/st117_222_2.ob2.s1.log', 'final1122/item3/genjobs/st117_222_2.ob2.s2.log']
f92 = [(fl, os.path.exists(fl), [g for g, x in ob2.get('st117_222_2', []) if x == fl]) for fl in f92files]
if nver != 8:
    problems.append('E: obcert/verify.log has %d VERIFIED lines (expected 8)' % nver)
for fl, ex, g in f92:
    if not ex or not g or not all(int(x[1]) == 16 and int(x[2]) == 15 and int(x[3]) == 1 for x in g):
        problems.append('E: F92 log %s missing or not dimZ 16 = dimB 15 + KSrank 1' % fl)
f92_in_manifest = 'st117_222_2.ob2.s{1,2}.log' in man and 'dim Z 16 = dim B 15 + KS rank 1' in man

# ---------------------------------------------------------------- F. domain certificates
dc = open('final1122/item9/domain_certificates.md').read() if os.path.exists('final1122/item9/domain_certificates.md') else ''
F = [(r['label'], r['family'], r['domain'], r['family'] in dc or (' %s ' % r['label']) in dc or ('| %s |' % r['label']) in dc)
     for r in mx if r['domain']]
for x in F:
    if not x[3]:
        problems.append('F: %s (%s) has domain "%s" but is not in domain_certificates.md' % x[:3])

# ---------------------------------------------------------------- consistency with summary.json
chk = [('maximal', len(mx), summ['maximal']), ('maximal_certified', sum(1 for b in B if b[2] != 'uncertified'), summ['maximal_certified']),
       ('closure_links', len(C), summ['closure_links']), ('maximal_domain', len(F), summ['maximal_domain'])]
for k, a, b in chk:
    if a != b:
        problems.append('count %s: audit %d vs summary.json %d' % (k, a, b))

# ---------------------------------------------------------------- report
res = dict(root=ROOT, A=A, B=B, C=C, D=D, F=F, counts=dict(A=cntA, B=cntB, C=cntC), problems=problems)
json.dump(res, open(os.path.join(OUTD, 'audit_manifest.json'), 'w'), indent=1, default=list)
o = ['# Certificate-to-claim audit (v42 review, P0 item 2)', '',
     'Generated by `final1122/item10/audit_manifest.py` on `%s`. It reads only the shipped data and logs (no recomputation);' % ROOT,
     'the overnight rerun of the Magma logs is reported separately (`rerun_1123.md`).', '',
     '**Field**: generic = exact over the function field of the family (Q(ζ_N) for strata); point = exact at an explicit point;',
     'mod p = screen. For regularity (B), "point" means the certificate is computed at one random exact point and the',
     'generic member follows by semicontinuity (Thm 8.3.1): stage NE, QC and KM.', '',
     '**Problems found: %d.**' % len(problems), '']
o += ['## Counts', '', '| claim | audit | summary.json / paper |', '|---|---|---|']
for k, a, b in chk:
    o.append('| %s | %d | %d |' % (k, a, b))
o += ['', '| A. maximality certificates | %s |' % ', '.join('%s %d' % kv for kv in sorted(cntA.items())),
      '| (of the point ones) order-2 obstruction | %d |' % obsA,
      '| B. regularity certificates | %s |' % ', '.join('%s %d' % kv for kv in sorted(cntB.items())),
      '| C. closure links | %s |' % ', '.join('%s %d' % kv for kv in sorted(cntC.items())),
      '| D. Appendix B EXACTCHECK OK | %d / %d |' % (sum(1 for d in D if d[2] != 'MISSING'), len(D)),
      '| E. obstruction certificates VERIFIED | %d / 8 |' % nver,
      '| E. F92 in MANIFEST.md with its two OB2DIMS logs | %s |' % ('yes' if f92_in_manifest and all(x[1] for x in f92) else 'NO'),
      '| F. domain families listed in domain_certificates.md | %d / %d |' % (sum(1 for x in F if x[3]), len(F)), '']
if problems:
    o += ['## Problems', ''] + ['- ' + p for p in problems] + ['']
o += ['## A. Maximality, per family', '', '| family | component | field | certificate | log |', '|---|---|---|---|---|']
o += ['| %s | %s | %s | %s | `%s` |' % a for a in A]
o += ['', '## B. Regularity, per family', '', '| family | component | field | certificate | log |', '|---|---|---|---|---|']
o += ['| %s | %s | %s | %s | `%s` |' % b for b in B]
o += ['', '## D. Appendix B', '', '| family | component | field | line | log |', '|---|---|---|---|---|']
o += ['| %s | %s | %s | %s | `%s` |' % d for d in D]
o += ['', '## C. Closure links (one witnessing line per family)', '', '| family | parent | tag | log | field | parent resolved |', '|---|---|---|---|---|---|']
o += ['| %s | %s | %s | `%s` | %s | %s |' % c for c in C]
open(os.path.join(OUTD, 'audit_manifest.md'), 'w').write('\n'.join(o) + '\n')
print('\n'.join(o[:40]))
print('problems:', len(problems))
