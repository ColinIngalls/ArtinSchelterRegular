"""make_paper_summary.py [OUT=../paper_data] (2026-10-24): run after make_paper_data.py.  Reads the CSVs it wrote
(+ status_1024/ck.txt for the source of each KS verdict and status_1024/candidates.json) and writes, into OUT:
  PAPER_DATA.md          one self-contained document for writing the paper: current theorem / conjecture with all
                         numbers, uncomputed strata, strata overview, maximal families up to Galois and twist, all
                         families up to Galois, unresolved families, unclassified components, levels of certainty;
  uncomputed_strata.csv  E (EXCLUDED) and U (COMPLETE_UNCERTIFIED: completeness only probabilistic);
  galois_classes.csv     all candidate families up to Galois conjugation (one row per class);
  twist_classes.csv      all candidate families up to Galois conjugation and finite automorphism twists.
Classes are named by their representative component (stable across snapshots); maximal ones also carry the
F/G/T labels of maximal_families.csv (which shift when families are added)."""
import csv, json, os, re, sys, collections, datetime
OUT = sys.argv[1] if len(sys.argv) > 1 else '../paper_data'
D = 'status_1024'
rd = lambda f: list(csv.DictReader(open(os.path.join(OUT, f))))
fams, maxi, strata = rd('families.csv'), rd('maximal_families.csv'), rd('strata.csv')
uncl, excl = rd('unclassified_components.csv'), rd('excluded_strata.csv')
summ = json.load(open(os.path.join(OUT, 'summary.json')))
cand = json.load(open(D + '/candidates.json'))
S = {int(s['stratum']): s for s in strata}
F = {f['family']: f for f in fams}
key = lambda n: (int(n[2:5]), n.split('_')[1], [int(x) if x.isdigit() else x for x in re.split(r'(\d+)', n.split('_', 2)[2])])

# ---- source of each KS verdict: generic point (exact) / random point (KSp) / Galois conjugate / obstruction
src = {}
for l in open(D + '/ck.txt'):
    m = re.match(r'override_(kspoint|obstruction)/(st\S+)\.log:KSVERDICT', l)
    if m: src[m.group(2)] = {'kspoint': 'point', 'obstruction': 'obstruction'}[m.group(1)]
for n, r in cand.items():
    if r.get('KS_via_galois'): src[n] = 'galois:' + r['KS_via_galois']
src['st117_222_2'] = 'point'   # final1122 item 3: KS COMPONENT at an exact smooth point (Prop 9.2)
def ks_src(f):
    s = [src.get(m, 'generic') for m in f['members'].split()]
    return 'generic' if 'generic' in s else s[0]
for f in fams:
    f['KS_source'] = ks_src(f)
    # KS certainty: COMPONENT is a certificate from every source; NOT_COMPONENT only at the generic point (or via a
    # conjugate whose verdict was generic)
    s = f['KS_source']
    f['KS_certified'] = str(f['KS'] == 'COMPONENT' or s == 'generic' or (s.startswith('galois:') and src.get(s[7:], 'generic') == 'generic'))

# ---- Hilbert series at random points (stageHp, evidence): largest d correct for every seed
HP = {}
if os.path.exists(D + '/hp_raw.txt'):
    for l in open(D + '/hp_raw.txt'):
        m = re.match(r'HPVERDICT (\d+) (\S+) (\S+) (\S+) (\d+) seed=(\d+)', l)
        if m:
            n = 'st%03d_%s_%s' % (int(m.group(1)), m.group(2), m.group(3))
            d = int(m.group(5)) if m.group(4) == 'CORRECT_TO_DEGREE' else int(m.group(5)) - 1
            HP.setdefault(n, {})[m.group(6)] = max(HP.get(n, {}).get(m.group(6), 0), d)   # per seed: deepest run
HP = {n: min(v.values()) for n, v in HP.items()}                                            # all seeds agree
def hilb(f):
    g = int(f['hilbert_deg'] or 0); p = max([HP.get(m, 0) for m in f['members'].split()])
    return str(g) if p <= g else '%d (%d at random points)' % (g, p)

# ---- closure links (11-21 fix): a plain stage-U link (logs_U) tests the GENERIC point of the child family exactly
# against the exact (saturated) closure of the target component -> exact for every child, rigid or not.  A ub2 link
# (logs_U_ub2, centraliser basis change) is tested at a random specialisation -> exact only for a rigid child
# (moduli 0), else evidence.  Chains of exact links to a maximal family.  (Before 11-21: exact iff rigid, whatever
# the source.)  logs_Ug (stageUg_tail.m, 11-21): centraliser basis change solved at the generic point -> exact.
# Same logic as closure_sources.py.
import glob
famof = {}
for f in fams:
    for m in f['members'].split(): famof[m] = f['family']
ulink = collections.defaultdict(set)       # child family -> {(parent family, exact?)}
for sub, plain, tag in (('logs_U', True, 'UCONTAINED'), ('logs_U_ub2', False, 'UCONTAINED'), ('logs_Ug', True, 'UGCONTAINED')):
    for fn in glob.glob(os.path.join(D, sub, '*.log')):
        a = os.path.basename(fn).split('__')[0]
        if a not in famof: continue
        for m in re.finditer(r'^%s \d+ \S+ \S+ (\S+) ' % tag, open(fn, errors='replace').read(), re.M):
            ulink[famof[a]].add((famof.get(m.group(1), m.group(1)), plain))   # ub2 (random point): never exact
# final1122 item 4 (ug_split/, 11-22): Ug links into torsion-split pieces, solved at the generic point -> exact
for fn in glob.glob('ug_split/*.ugs.log'):
    a = os.path.basename(fn).split('.')[0]
    if a not in famof: continue
    for m in re.finditer(r'^UGSCONTAINED \d+ \S+ \S+ (\S+) ', open(fn, errors='replace').read(), re.M):
        ulink[famof[a]].add((famof.get(m.group(1), m.group(1)), True))
# final1122 item 3 (11-22): stage U (plain, exact) and Ug (exact) for the 3 formerly unclassified candidates
for fn in glob.glob('../final1122/item3/U/stageU/*.log'):
    a = os.path.basename(fn).split('__')[0]
    if a not in famof or '.ub2.' in fn: continue      # ub2 = random point: not used here (none was run)
    for tag in ('UCONTAINED', 'UGCONTAINED'):
        for m in re.finditer(r'^%s \d+ \S+ \S+ (\S+) ' % tag, open(fn, errors='replace').read(), re.M):
            ulink[famof[a]].add((famof.get(m.group(1), m.group(1)), True))
par = {f['family']: [p for p in f['in_closure_of'].split()] for f in fams}
up = {n: {famof.get(p, p) for p in ps} for n, ps in par.items()}   # parents (all links), for the tables
exact_res = {f['family'] for f in fams if f['maximal'] == 'True'}
ev_res = set(exact_res)
changed = True
while changed:
    changed = False
    for n, f in F.items():
        for p, ex in ulink[n]:
            if n not in ev_res and p in ev_res: ev_res.add(n); changed = True
            if n not in exact_res and ex and p in exact_res: exact_res.add(n); changed = True
for f in fams:
    f['closure'] = 'maximal' if f['maximal'] == 'True' else ('exact' if f['family'] in exact_res else
                   ('evidence' if f['family'] in ev_res else 'none'))

# ---- labels of maximal families
FL = {m['family']: (m['label'], m['galois_label'], m['twist_label']) for m in maxi}
def eta(sid):
    s = S[sid]; return 'N=%s e=(%s)' % (s['N'], s['e'].replace(' ', ','))

# ---- Galois and twist classes
def classes(col):
    c = collections.defaultdict(list)
    for f in fams: c[f[col]].append(f)
    return c
def crow(rep, fs, kind):
    fs = sorted(fs, key=lambda f: key(f['family']))
    mx = [f for f in fs if f['maximal'] == 'True']
    lab = sorted({FL[f['family']][0] for f in mx}, key=lambda x: int(x[1:]))
    st = sorted({int(f['stratum']) for f in fs})
    return dict(representative=fs[0]['family'], families=' '.join(f['family'] for f in fs), n_families=len(fs),
                strata=' '.join(map(str, st)), rank=fs[0]['rank'], eta=eta(st[0]), combo=fs[0]['combo'],
                moduli=fs[0]['moduli'], family_dim=fs[0]['family_dim'], HH2=fs[0]['HH2'], KSrank=fs[0]['KSrank'],
                KS=fs[0]['KS'], KS_source=fs[0]['KS_source'], maximal=str(bool(mx)),
                F_labels=' '.join(lab), G_label=' '.join(sorted({FL[f['family']][1] for f in mx})),
                T_label=' '.join(sorted({FL[f['family']][2] for f in mx})),
                certificate=' '.join(sorted({f['certificate'] for f in fs if f['certificate']})) or 'NONE',
                hilbert_deg=min(int(f['hilbert_deg'] or 0) for f in fs),
                hilbert=min((hilb(f) for f in fs), key=lambda x: int(x.split()[0])),
                closure=fs[0]['closure'], in_closure_of=' '.join(sorted({F[p]['galois_class'] if p in F else p
                    for f in fs for p in up[f['family']]}, key=key)),
                known=' '.join(sorted({k for f in fs for k in f['known'].split()})), stratum_status=fs[0]['stratum_status'])
gal = sorted((crow(r, fs, 'G') for r, fs in classes('galois_class').items()), key=lambda r: key(r['representative']))
tw = sorted((crow(r, fs, 'T') for r, fs in classes('twist_class').items()), key=lambda r: key(r['representative']))
cols = list(gal[0])
for name, rows in (('galois_classes.csv', gal), ('twist_classes.csv', tw)):
    with open(os.path.join(OUT, name), 'w', newline='') as fh:
        w = csv.DictWriter(fh, cols); w.writeheader(); w.writerows(rows)

# ---- uncomputed strata: E (excluded) and U (completeness only mod p)
unc = []
for s in strata:
    if s['status'] in ('EXCLUDED', 'COMPLETE_UNCERTIFIED'):
        unc.append(dict(stratum=s['stratum'], set='E' if s['status'] == 'EXCLUDED' else 'U', status=s['status'],
                        rank=s['rank'], N=s['N'], e=s['e'], P=s['P'], n_coeffs=s['n_coeffs'], combos=s['combos'],
                        n_candidates=s['n_candidates'], n_maximal=s['n_maximal'], note=s['note']))
with open(os.path.join(OUT, 'uncomputed_strata.csv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, list(unc[0])); w.writeheader(); w.writerows(unc)
E = [u for u in unc if u['set'] == 'E']; U = [u for u in unc if u['set'] == 'U']

# ---- numbers for the statements
cert_strata = {int(s['stratum']) for s in strata if s['status'] == 'COMPLETE'}
fc = [f for f in fams if int(f['stratum']) in cert_strata]
fnotE = [f for f in fams if f['stratum_status'] != 'EXCLUDED']
gal_of = lambda fs: {f['galois_class'] for f in fs}
tw_of = lambda fs: {f['twist_class'] for f in fs}
mx_c = [f for f in fc if f['maximal'] == 'True']
mx_notE = [f for f in fnotE if f['maximal'] == 'True']
uncl_c = [u for u in uncl if int(u['stratum']) in cert_strata]
cnt = lambda fs, k: collections.Counter(f[k] for f in fs)
mxu = [m for m in maxi if not m['certificate']]
unres = [f for f in fams if f['resolved'] != 'True']

def mdtable(rows, cols, heads=None):
    heads = heads or cols
    out = ['| ' + ' | '.join(heads) + ' |', '|' + '---|' * len(cols)]
    for r in rows: out.append('| ' + ' | '.join(str(r[c]).replace('|', '/') for c in cols) + ' |')
    return '\n'.join(out)
short = lambda s, n=90: (s[:n] + '...') if len(s) > n else s

L = []
A = L.append
A(f"""# Classification of Koszul AS-regular algebras of dimension 4 by Nakayama stratum -- data for the paper

Snapshot **{datetime.date.today()}**, generated by `classify/make_paper_summary.py` from the files in this directory
(themselves from `classify/make_paper_data.py` and `classify/status_table_1024.py`).  **Numbers change as computations
finish; regenerate rather than edit.**  Machine-readable versions of every table are the CSV files listed at the end.

Conventions.  `A` is a Koszul AS-regular algebra of global dimension 4 (4 generators, 6 quadratic relations,
`H_A = (1-t)^-4`) which is a domain.  `eta(A)` is the semisimple part of its Nakayama automorphism, a point of
`G_m^4 / S_4` (pipeline convention eta = -mu^-1; see the paper's Convention conv:eta).  Stage A divides the torus into
**{summ['strata']} strata**; stratum `T` has branches `eta_i = zeta_N^(e_i) * prod_j s_j^(P[j][i])` (columns `N`, `e`,
`P` of `strata.csv`; `rank` = 4 - dim of the stratum = 4 - #rows of P; `atoms` = the closed atom set `T`).
"Family" = a component of the space of `T`-supported twisted superpotentials over the stratum that survives every
necessary condition (candidate); families are identified up to relabelling (GL_4), and grouped up to Galois
conjugation (`G`) and twisting by finite automorphism groups (`T`).  "Up to ..." in the statements always means: up
to GL_4, continuous diagonal twists, and a unipotent Zhang twist.

## 1. Main statements (current versions)

Let **E** = the {len(E)} *uncomputed* strata (some rank combination not decomposed, Section 2a) and **U** = the
{len(U)} strata whose decomposition is complete only with a probabilistic (mod p) completeness check (Section 2b).

**Theorem (certified computations only).**  If `eta(A)` lies in none of the {len(E) + len(U)} strata of E u U, then up to
GL_4, continuous diagonal twists and a unipotent Zhang twist, `A` is a point of the closure of one of

- the **{len(fc)} candidate families** over the {len(cert_strata)} strata with status COMPLETE ({len(gal_of(fc))} up to
  Galois conjugation, {len(tw_of(fc))} up to Galois and finite twists; `galois_classes.csv`), or
- one of the **{len(uncl_c)} unclassified components** over these strata (`unclassified_components.csv`; no generic
  point found, so it is not known whether they contain regular algebras): {', '.join(u['component'] for u in uncl_c)}.

Moreover, among these {len(fc)} families:
- **{len(mx_c)} are maximal** ({len(gal_of(mx_c))} up to Galois, {len(tw_of(mx_c))} up to twist): `GL_4 . F` is dense in an
  irreducible component (KS COMPONENT at the generic point or at some point, both certificates; for
  {sum(1 for f in mx_c if f['KS_source'] == 'obstruction')} of them instead an HH2 class obstructed at order 2: exact certificates in classify/obcert, Prop. 9.1.1 of the paper).
  The generic member of {sum(1 for f in mx_c if f['certificate'])} of them is certified AS-regular
  ({', '.join('%s %d' % kv for kv in cnt([f for f in mx_c if f['certificate']], 'certificate').most_common())}).
- {sum(1 for f in fc if f['closure'] == 'exact')} non-maximal families lie in the closure of a maximal family by an exact
  computation (containment of the generic point in the exact closure, chained to a maximal family);
  {sum(1 for f in fc if f['closure'] == 'evidence')} more do so by evidence only (a link tested only at random points);
  {sum(1 for f in fc if f['closure'] == 'none')} are not known to lie in the closure of a maximal family.
- KS "not a component" is exact for {sum(1 for f in fc if f['maximal'] != 'True' and f['KS_certified'] == 'True')} of the
  {sum(1 for f in fc if f['maximal'] != 'True')} non-maximal families, and evidence (random point, 2 seeds) for the rest.

**Conjecture (all computations, certified or not).**  If `eta(A)` is not in E ({len(E)} strata), then up to GL_4,
continuous diagonal twists and a unipotent Zhang twist, `A` lies in the closure of one of the **{summ['maximal']} maximal
families F1-F{summ['maximal']}** ({summ['maximal_galois']} up to Galois conjugation, {summ['maximal_twist']} up to twist; Section 3), or on one of
the **{len(unres)} unresolved families** (Section 5) or one of the **{len(summ['unclassified_in_computed_strata'])} unclassified
components** (Section 6).  The generic member of every maximal family is AS-regular ({summ['maximal_certified']} certified;
the {len(mxu)} uncertified ones are {', '.join('%s (%s)' % (m['label'], m['family']) for m in mxu)}).

What the conjecture adds to the theorem: the strata of U (mod-p completeness: {', '.join(u['stratum'] for u in U)}), the
uncertified maximal families, KS verdicts "not a component" at random points.
*Stronger form (speculative):* the unresolved families and unclassified components contain no AS-regular algebra
outside the closures of F1-F{summ['maximal']}.

Status counts: {summ['strata_status']}; {summ['candidate_components']} candidate components -> {summ['families']} families
({len({f['galois_class'] for f in fams})} up to Galois, {len({f['twist_class'] for f in fams})} up to twist); {summ['resolved']} resolved
(maximal or in the closure of a maximal family), {len(unres)} unresolved.
""")

A('## 2. Uncomputed strata\n')
A(f'### 2a. E: excluded ({len(E)} strata; some rank combination NOT_COMPUTED or PARTIAL)\n')
A(mdtable(E, ['stratum', 'rank', 'N', 'e', 'n_coeffs', 'combos', 'n_candidates', 'n_maximal']))
A('\nNotes: ' + '; '.join('st%s: %s' % (u['stratum'], short(u['note'], 200)) for u in E if u['note']) + '\n')
A(f'### 2b. U: complete, completeness only mod p ({len(U)} strata)\n')
A(mdtable(U, ['stratum', 'rank', 'N', 'e', 'n_coeffs', 'combos', 'n_candidates', 'n_maximal']))
A('\n' + '; '.join('st%s: %s' % (u['stratum'], short(u['note'], 300)) for u in U if u['note']) + '\n')

A('## 2c. All strata\n')
bys = collections.Counter((s['rank'], s['status']) for s in strata)
A(mdtable([dict(rank=r, **{st: bys[(r, st)] for st in ('COMPLETE', 'COMPLETE_UNCERTIFIED', 'EXCLUDED')},
                total=sum(bys[(r, st)] for st in ('COMPLETE', 'COMPLETE_UNCERTIFIED', 'EXCLUDED')))
           for r in sorted({s['rank'] for s in strata})], ['rank', 'COMPLETE', 'COMPLETE_UNCERTIFIED', 'EXCLUDED', 'total']))
empty = [s['stratum'] for s in strata if s['status'] == 'COMPLETE' and s['n_candidates'] == '0' and s['n_unclassified'] == '0']
A(f'\n{len(empty)} COMPLETE strata have no candidate component at all (no Koszul AS-regular domain has eta there).\n')
for s in strata: s['n_atoms'] = len(json.loads(s['atoms']))
A(mdtable(strata, ['stratum', 'rank', 'N', 'e', 'n_atoms', 'n_coeffs', 'status', 'n_components', 'n_candidates', 'n_families', 'n_maximal', 'n_unclassified'],
          ['st', 'rank', 'N', 'e', 'atoms', 'coeffs', 'status', 'comps', 'cands', 'fams', 'max', 'uncl']))

A(f"\n## 3. Maximal families ({summ['maximal']}; {summ['maximal_galois']} up to Galois, {summ['maximal_twist']} up to twist)\n")
A('Up to twist (one row per T class; relations of every F in `maximal_relations.txt` and `maximal_families.csv`):\n')
mt = [r for r in tw if r['maximal'] == 'True']
A(mdtable(mt, ['T_label', 'G_label', 'F_labels', 'representative', 'strata', 'eta', 'moduli', 'HH2', 'certificate', 'hilbert', 'known', 'stratum_status'],
          ['T', 'G', 'F', 'representative', 'st', 'eta', 'moduli', 'HH2', 'certificate', 'Hilb', 'known algebras', 'stratum']))
A('\nUp to Galois (one row per G class):\n')
mg = [r for r in gal if r['maximal'] == 'True']
A(mdtable(mg, ['G_label', 'T_label', 'F_labels', 'representative', 'eta', 'family_dim', 'moduli', 'HH2', 'KSrank', 'KS_source', 'certificate'],
          ['G', 'T', 'F', 'representative', 'eta', 'dim', 'moduli', 'HH2', 'KSrank', 'KS from', 'certificate']))

A(f"\n## 4. All families up to Galois conjugation ({len(gal)} classes; {len(tw)} up to twist)\n")
A('`closure`: maximal / exact (chain of exact links to a maximal family: generic point in the exact closure) / evidence (a link at random points) / none.  `parents`: the '
  'Galois classes whose closure contains it (stage U).\n')
A(mdtable(gal, ['representative', 'F_labels', 'n_families', 'rank', 'eta', 'moduli', 'KS', 'KS_source', 'certificate', 'closure', 'in_closure_of', 'stratum_status'],
          ['class', 'F', '#fam', 'rank', 'eta', 'moduli', 'KS', 'KS from', 'certificate', 'closure', 'parents', 'stratum']))

A(f'\n## 5. Unresolved families ({len(unres)}): not maximal, no closure link to a maximal family found\n')
A(mdtable(unres, ['family', 'members', 'stratum', 'moduli', 'HH2', 'KSrank', 'KS', 'KS_source', 'certificate', 'hilbert_deg']))
A(f"\n## 6. Unclassified components ({len(summ['unclassified_in_computed_strata'])}, strata not in E)\n")
A(mdtable(uncl, ['component', 'stratum', 'combo', 'dim', 'combo_status', 'stageC', 'TG2']))
A('\nPrime ideals: `unclassified_components_ideals.m`.\n')

A("""## 7. Levels of certainty

| ingredient | status |
|---|---|
| strata, rank combinations, dead filters (cascade, Caines degree, term rank, two-generator) | exact |
| stage-B decomposition of COMPLETE strata | exact (Magma radical decomposition, or M2 primes with an exact covering certificate) |
| stage-B decomposition of U strata | primes exact (GB + reduction-lemma primality); completeness mod p only |
| DEAD_HILBERT | exact (generic point fails dim A_d for some d <= 8; upper semicontinuity) |
| regularity certificates (QGB, Ore, normal element, skew Clifford, Koszul complex, known algebra) | exact (Koszul complex: exactness at one random point p in all degrees, from finite module Groebner bases; the generic point follows by semicontinuity) |
| KS COMPONENT | a certificate, at the generic point or at any point (KSp) |
| KS NOT_COMPONENT | exact at the generic point; at a random point (KSp, 2 seeds): evidence |
| closure links (stage U) | exact at the generic point: plain links, and links with a basis change in the centraliser of eta solved over the function field (stage Ug, logs_Ug); the old random-point ub2 links are no longer used |
| Galois / isomorphism / finite-twist classes (stage I) | exact |
| Hilbert series of a maximal family | checked to degree `hilbert_deg` at the generic point (8 for most); where lower, also at 2 random points (stageHp, evidence) |

## 8. Files in this directory

| file | contents |
|---|---|
| `PAPER_DATA.md` | this document |
| `README.md` | the same statements in prose + how to regenerate |
| `summary.json` | all headline counts |
| `strata.csv` | the 136 strata: branch (N, e, P), atoms, status, per-combination status, counts |
| `uncomputed_strata.csv` | E and U with notes |
| `combos.csv` | stratum x rank combination status |
| `components.csv` | every stage-B component and its final verdict |
| `families.csv` | all candidate families (one row per family over C) |
| `galois_classes.csv`, `twist_classes.csv` | families up to Galois / up to Galois and finite twists |
| `maximal_families.csv`, `maximal_relations.txt` | F1-F%d with eta, labels, invariants and generic relations |
| `unclassified_components.csv`, `unclassified_components_ideals.m` | the unclassified components |
| `tex/` | LaTeX fragments \\input by the paper (macros, tables, appendix of relations) |
""" % summ['maximal'])
open(os.path.join(OUT, 'PAPER_DATA.md'), 'w').write('\n'.join(L) + '\n')
print('wrote PAPER_DATA.md,', len(gal), 'Galois classes,', len(tw), 'twist classes,', len(unc), 'uncomputed strata')
print('theorem: %d families (%d G, %d T) in %d COMPLETE strata, %d unclassified; maximal %d; closure exact %d evidence %d none %d'
      % (len(fc), len(gal_of(fc)), len(tw_of(fc)), len(cert_strata), len(uncl_c), len(mx_c),
         sum(1 for f in fc if f['closure'] == 'exact'), sum(1 for f in fc if f['closure'] == 'evidence'), sum(1 for f in fc if f['closure'] == 'none')))
