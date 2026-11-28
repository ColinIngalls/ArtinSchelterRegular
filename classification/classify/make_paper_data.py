"""make_paper_data.py [OUT=../paper_data]: the data behind the classification theorem, from status_1024/.

Inputs (classify/): strata.json; status_1024/{stageB_summary.json, b_raw.txt (STRATUM/COMBO/UNCERTIFIED_COVER/
PARTIAL_TREE lines of m2box stageB/*.log), dual_raw.txt (DualPairs of stageB/stNNN.m), ck_raw.txt (VERDICT/MODULI/
KVERDICT/KSVERDICT/RVERDICT lines of stageC/RC/K/KSp logs), state.jsonl (scheduler), tg2_raw.txt (TG2VERDICT lines of
stageTG2/*.log), rel_raw.txt (REL lines of stageC/RC logs), candidates.json + maximal_families.json + resolved.json
(status_table_1024.py)}.

Outputs (OUT/): strata.csv, combos.csv, components.csv, families.csv, maximal_families.csv, excluded_strata.csv,
unclassified_components.csv, maximal_relations.txt, summary.json, tex/{macros,tab_excluded,tab_maximal,
tab_unclassified,app_relations}.tex.  README.md is written by hand."""
import json, re, os, sys, csv, glob, itertools, collections
OUT = sys.argv[1] if len(sys.argv) > 1 else '../paper_data'
D = 'status_1024'
os.makedirs(OUT + '/tex', exist_ok=True)
S = {s['id']: s for s in json.load(open('strata.json'))}
summ = {int(k): v for k, v in json.load(open(D + '/stageB_summary.json')).items()}
cand = json.load(open(D + '/candidates.json'))
maxj = json.load(open(D + '/maximal_families.json'))
resj = json.load(open(D + '/resolved.json'))
# final1122 (2026-11-22): exact results of the last computational round (final1122/item8/overrides.json, built by
# final1122/item8/make_overrides.py from the item logs).  status_1024/ itself is unchanged.
OVF = '../final1122/item8/overrides.json'
OVR = json.load(open(OVF)) if os.path.exists(OVF) else None
NEWMAX = []
if OVR:
    for f, r in OVR['new_families'].items():
        r = dict(r, family=f, galois=f, twist={}); cand[f] = r
    NEWMAX = sorted(OVR['new_maximal'])
    unr = set(OVR['unresolved'])
    resj = dict(resj, resolved=sorted((set(resj['resolved']) | set(OVR['resolved']) | set(OVR['new_families'])) - unr))
    for f, ps in OVR['extra_parents'].items(): cand[f]['closure_of'] = sorted(set(cand[f]['closure_of']) | set(ps))
# The torsion-split pieces st112_222_8g2 and st112_222_10g2 are the u1 -> -u1 images of 8g1 and 10g1 (equal prime
# ideals after u1 -> -u1, where the chart parameter u1 has s = u1^2; exact, normal_forms/f83f84/).  So st112_222_8 and
# st112_222_10 are one component each, counted once, through the pieces 8g1 and 10g1.
MERGED = {'st112_222_8g2': 'st112_222_8g1', 'st112_222_10g2': 'st112_222_10g1'}
for n in MERGED: cand.pop(n, None)
for r in cand.values(): r['closure_of'] = sorted({MERGED.get(t, t) for t in r['closure_of']})
maxj = dict(maxj, maximal=[f for f in maxj['maximal'] if f not in MERGED])
resj = dict(resj, resolved=[f for f in resj['resolved'] if f not in MERGED])

# ---------------------------------------------------------------- stage B: combos per stratum
dual = {int(re.search(r'st(\d+)\.m', l).group(1)): [tuple(map(int, p)) for p in re.findall(r'<(\d+),\s*(\d+)>', l)]
        for l in open(D + '/dual_raw.txt')}
caps, nblk, done, mark = {}, {}, collections.defaultdict(set), collections.defaultdict(dict)
for l in open(D + '/b_raw.txt'):
    f, line = l.split(':', 1)
    m = re.search(r'stageB/st(\d+)(_c\d+)?(\.[^/]*)?\.log', f)
    if m.group(3): continue                      # alternative runs (fin_*, magma_timeout, ...): not the installed log
    sid, cc = int(m.group(1)), m.group(2)
    if line.startswith('STRATUM') and 'caps=' in line:
        caps[sid] = [int(x) for x in re.search(r'caps=\[([^\]]*)\]', line).group(1).split(',')]
    if line.startswith('STRATUM') and 'blocks=' in line:
        nblk[sid] = len(re.search(r'blocks=\[([^\]]*)\]', line).group(1).split(','))
    if line.startswith('COMBO'):
        done[sid].add(tuple(int(x) for x in re.search(r'\[([^\]]*)\]', line).group(1).split(',')))
    if cc and line.startswith('UNCERTIFIED_COVER'): mark[sid].setdefault(cc[2:], ('UNCERT', line.split(' ', 1)[1].strip()))
    if cc and line.startswith('PARTIAL_TREE'): mark[sid][cc[2:]] = ('PARTIAL', line.split(' ', 1)[1].strip())
def combos_of(sid):
    if sid in caps:
        return [r for r in itertools.product(*[range(c + 1) for c in caps[sid]])
                if sum(r) == 6 and all(r[a - 1] == r[b - 1] for a, b in dual.get(sid, []))]
    # st132/133 (main log never printed caps; blocks 10x10, 6x6, no dual pair) and st134-136 (one 16x16 block)
    return [(i, 6 - i) for i in range(1, 7)] if nblk.get(sid) == 2 else [(6,)]
cstr = lambda r: ''.join(map(str, r))
combo_rows, strat_combo = [], {}
for sid in sorted(S):
    cs = combos_of(sid)
    assert len(cs) == summ[sid]['combos'], (sid, cs, summ[sid]['combos'])
    st = {}
    for r in cs:
        k = cstr(r)
        if r not in done[sid]: st[k] = 'NOT_COMPUTED'
        elif k in mark[sid]: st[k] = {'UNCERT': 'COMPLETE_UNCERTIFIED', 'PARTIAL': 'PARTIAL'}[mark[sid][k][0]]
        else: st[k] = 'COMPLETE'
    strat_combo[sid] = st

# ---------------------------------------------------------------- per-component verdicts
C, K, KS, RV, MOD = {}, {}, {}, {}, {}
for l in open(D + '/ck_raw.txt'):
    f, line = l.split(':', 1)
    d, n = os.path.dirname(f), os.path.basename(f)[:-4]
    n = re.sub(r'(_KS|_I|\.s\d)$', '', n)
    w = line.split()
    if line.startswith('VERDICT') and d in ('stageC', 'stageRC', 'stageK') and C.get(n) != 'CANDIDATE': C[n] = w[4]
    elif line.startswith('KVERDICT'): K[n] = w[4]
    elif line.startswith('KSVERDICT'): KS[n] = w[4]
    elif line.startswith('RVERDICT'): RV[n] = w[4]
    elif line.startswith('MODULI'): MOD[n] = dict(re.findall(r'(\w+)=(\d+)', line))
state = {}
for l in open(D + '/state.jsonl'):
    try: r = json.loads(l)
    except ValueError: continue
    state[r['job']] = r['status']
HILB = collections.defaultdict(int)     # largest d with dim A_d correct at the generic point (stage C/RC HILB lines)
if os.path.exists(D + '/hilb_raw.txt'):
    for l in open(D + '/hilb_raw.txt'):
        m = re.search(r'stage(?:C|RC)/(\S+?)(?:_KS|_I)?\.log:HILB \S+ \S+ \S+ degree (\d+) dim (\d+) expected (\d+)', l)
        if m and m.group(3) == m.group(4): HILB[m.group(1)] = max(HILB[m.group(1)], int(m.group(2)))
if OVR:
    for f, r in OVR['new_families'].items(): HILB[f] = r['hilbert_deg']
TG2 = {}
if os.path.exists(D + '/tg2_raw.txt'):
    for l in open(D + '/tg2_raw.txt'):
        m = re.search(r'TG2VERDICT (\d+) (\d+) (\d+) (\S+) pair=\[([^\]]*)\] deficit=(\d+)', l)
        if m: TG2['st%03d_%s_%s' % (int(m.group(1)), m.group(2), m.group(3))] = (m.group(4), m.group(5).replace(' ', ''), m.group(6))
# torsion splits (split_torsion.py) and extension-field pieces (interp5x) replace their parent component
pieces = collections.defaultdict(list)
for n in sorted(set(cand) | set(C)):             # C: pieces killed in stage C (st115 x60, DEAD_HILBERT) are not in cand
    if n in ('st091_2211_7g1', 'st091_2211_7g2'): continue   # = DUP below: duplicates of st091_2211_7, not pieces
    if n in MERGED: continue                                 # the u1 -> -u1 image of another piece (above)
    m = re.match(r'(st\d+_\d+_\d+)(g\d+|_x\d+_\d+)$', n) or re.match(r'(st\d+_\d+)_(x\d+_\d+)$', n)
    if m: pieces[m.group(1)].append(n)
DUP = {'st091_2211_7g1', 'st091_2211_7g2'}       # duplicates of st091_2211_7 (status_table_1006)
comp_rows = []
for sid in sorted(S):
    for c in summ[sid]['components']:
        n = 'st%03d_%s_%d' % (sid, cstr(c['combo']), c['comp'])
        cst = strat_combo[sid][cstr(c['combo'])]
        row = dict(component=n, stratum=sid, combo=cstr(c['combo']), comp=c['comp'], dim=c['dim'],
                   zero=' '.join(map(str, c['zero'])), combo_status=cst, stageB=c['verdict'], stageC='', TG2='', K='', KS='',
                   family='', final='', hilbert_deg=HILB.get(n, ''))
        if c['verdict'] != 'OPEN':
            row['final'] = c['verdict']
        else:
            v = C.get(n)
            if n in TG2: row['TG2'] = TG2[n][0] + ' pair=' + TG2[n][1]
            if n in cand:
                row['final'] = 'CANDIDATE'; row['family'] = cand[n]['family']
            elif v in ('DEAD_HILBERT', 'DEAD_TWO_GENERATOR'):
                row['final'] = v
            elif n in TG2 and TG2[n][0] == 'DEAD_TWO_GENERATOR':
                row['final'] = 'DEAD_TWO_GENERATOR'
            elif v == 'NO_POINT' and pieces.get(n):
                row['final'] = 'SPLIT:' + ' '.join(sorted(pieces[n]))
            else:
                row['final'] = 'UNCLASSIFIED'
            row['stageC'] = v or ('TIMEOUT' if state.get('C/' + n) == 'timeout' else 'NONE')
            row['K'] = K.get(n, ''); row['KS'] = KS.get(n, '')
        comp_rows.append(row)
# the pieces themselves (extension fields / torsion splits): one row each
for p, ps in pieces.items():
    sid = int(p[2:5])
    for n in ps:
        comp_rows.append(dict(component=n, stratum=sid, combo=p.split('_')[1], comp=n.split('_', 2)[2], dim='', zero='',
                              combo_status=strat_combo[sid][p.split('_')[1]], stageB='PIECE_OF ' + p, stageC=C.get(n, ''),
                              TG2='', K=K.get(n, ''), KS=KS.get(n, ''), family=cand[n]['family'] if n in cand else '',
                              final='CANDIDATE' if n in cand else (C.get(n) or 'UNCLASSIFIED')))
# x60 pieces of st115 (killed in stage C, not in cand) come from C above; their C verdict is final (DEAD_HILBERT)
if OVR:
    for row in comp_rows:
        o = OVR['components'].get(row['component'])
        if o: row['final'] = o['final']; row['family'] = o.get('family', '')

# ---------------------------------------------------------------- stratum status
def strat_status(sid):
    v = set(strat_combo[sid].values())
    if 'NOT_COMPUTED' in v or 'PARTIAL' in v: return 'EXCLUDED'
    return 'COMPLETE_UNCERTIFIED' if 'COMPLETE_UNCERTIFIED' in v else 'COMPLETE'
fam = collections.defaultdict(list)
for n, r in cand.items(): fam[r['family']].append(n)
maximal = set(maxj['maximal']) | set(NEWMAX)
res = set(resj['resolved'])
uncl = [r for r in comp_rows if r['final'] == 'UNCLASSIFIED' and strat_status(r['stratum']) != 'EXCLUDED']
eta_str = lambda s: ('e=(%s) N=%d' % (','.join(map(str, s['e'])), s['N'])) + (' P=%s' % s['P'] if s['P'] else '')
strata_rows = []
for sid in sorted(S):
    s = S[sid]
    rows = [r for r in comp_rows if r['stratum'] == sid]
    fs = {cand[n]['family'] for n in cand if cand[n]['stratum'] == sid}
    strata_rows.append(dict(stratum=sid, rank=s['rank'], N=s['N'], e=' '.join(map(str, s['e'])),
        P=json.dumps(s['P']), atoms=json.dumps(s['T']), n_coeffs=s['NC'], status=strat_status(sid),
        combos=' '.join('%s:%s' % kv for kv in strat_combo[sid].items()),
        n_components=len([r for r in rows if not r['stageB'].startswith('PIECE')]),
        n_candidates=len([r for r in rows if r['final'] == 'CANDIDATE']), n_families=len(fs),
        n_maximal=len(fs & maximal), n_unclassified=len([r for r in rows if r['final'] == 'UNCLASSIFIED']),
        note='; '.join('c%s %s: %s' % (k, v[0], v[1]) for k, v in sorted(mark[sid].items()))))

# ---------------------------------------------------------------- families
CERT = {'CERTIFIED_REGULAR': 'QGB', 'CERTIFIED_REGULAR_BY_ORE': 'Ore', 'CERTIFIED_REGULAR_BY_NORMAL': 'normal',
        'CERTIFIED_REGULAR_BY_SKEW_CLIFFORD': 'skew Clifford', 'CERTIFIED_REGULAR_VIA_KNOWN': 'known',
        'CERTIFIED_REGULAR_BY_DEGENERATION': 'degeneration', 'CERTIFIED_REGULAR_BY_KOSZUL_COMPLEX': 'Koszul complex'}
RANK = ['QGB', 'Ore', 'normal', 'skew Clifford', 'degeneration', 'Koszul complex', 'known']
def certificate(v):
    cs = set()
    for n in v:
        r = cand[n]
        if r['K'] == 'CERTIFIED_REGULAR': cs.add('QGB')
        if r['regular']: cs.add(CERT.get(r['R'], r['R'].replace('CERTIFIED_REGULAR_VIA_', '').lower()))
    return min(cs, key=lambda c: RANK.index(c) if c in RANK else 99) if cs else ''
# twist classes (finite automorphism twists, stage I) as in status_table: union-find over Galois classes
iso = json.load(open('stageI/run_1024/iso_classes.json'))
par = {}
def find(x):
    while par.setdefault(x, x) != x: x = par[x]
    return x
for n, t, hits in iso['twists']:
    for h in hits:
        if n in cand and h in cand:
            par[find(cand[iso['family'][n]]['galois'])] = find(cand[iso['family'][h]]['galois'])
fam_rows = {}
for f, v in sorted(fam.items()):
    r = cand[f]
    parents = sorted({cand[t]['family'] for n in v for t in cand[n]['closure_of'] if t in cand})
    known = sorted({k for n in v for k in cand[n].get('known', [])})
    fam_rows[f] = dict(family=f, stratum=r['stratum'], rank=r['rank'], N=r['N'], combo=f.split('_')[1],
        members=' '.join(sorted(v)), galois_class=r['galois'], twist_class=find(r['galois']),
        n_coeffs=S[r['stratum']]['NC'], family_dim=r['family_dim'], moduli=r['moduli'], HH2=r['HH2'], KSrank=r['KSrank'],
        KS=r['KS'], maximal=f in maximal, certificate=certificate(v), in_closure_of=' '.join(parents),
        resolved=f in res, known=' '.join(known), stratum_status=strat_status(r['stratum']),
        hilbert_deg=max([HILB.get(n, 0) for n in v]) or '',
        domain=(OVR['domain'].get(f, '') if OVR and f in maximal else ''))
if OVR:
    for f, c in OVR['family_certificate'].items():
        if not fam_rows[f]['certificate']: fam_rows[f]['certificate'] = c
# 2026-11-28: certificates found on the normal forms (normal_forms/nf_certificates.json; battery logs normal_forms/battery/)
NFC = 'normal_forms/nf_certificates.json'
if os.path.exists(NFC):
    for f, c in json.load(open(NFC)).items():
        if 'certificate' in c and not fam_rows[f]['certificate']: fam_rows[f]['certificate'] = c['certificate']
        if 'domain' in c and not fam_rows[f]['domain'] and fam_rows[f]['maximal']: fam_rows[f]['domain'] = c['domain']
        # a skew-polynomial weight degeneration found in the normal-form basis (battery/*_skew.m.log)
        if c.get('skewpoly') and fam_rows[f]['domain'] and 'skew' not in fam_rows[f]['domain']:
            fam_rows[f]['domain'] += ' (skew polynomial)'
# label the maximal families F_1..F_M by (stratum, combo, comp)
key = lambda f: (cand[f]['stratum'], f.split('_')[1], [int(x) if x.isdigit() else x for x in re.split(r'(\d+)', f.split('_', 2)[2])])
mlist = sorted(maximal - set(NEWMAX), key=key) + [f for f in NEWMAX if f in maximal]   # new ones (final1122) appended
label = {f: 'F%d' % (i + 1) for i, f in enumerate(mlist)}
glabel, tlabel = {}, {}
for f in mlist:
    glabel.setdefault(fam_rows[f]['galois_class'], 'G%d' % (len(glabel) + 1))
    tlabel.setdefault(fam_rows[f]['twist_class'], 'T%d' % (len(tlabel) + 1))
for f in fam_rows:
    fam_rows[f]['label'] = label.get(f, '')

# ---------------------------------------------------------------- relations (REL lines of the generic point)
rel = collections.defaultdict(list)
for l in open(D + '/rel_raw.txt'):
    f, line = l.split(':', 1)
    n = re.sub(r'(_KS|_I|\.s\d)$', '', os.path.basename(f)[:-4])
    rel[(n, os.path.dirname(f))].append(line.split(' ', 4)[4].strip())
# Named relations (11-21, relname/ on m2box: the stage-C/RC/K job up to the relations + relname_tail.m): every
# generator named -- s_j branch coordinates, u_j with s_j = u_j^L (SIMG lines), p_k free parameters, r, a, ...
# adjoined algebraic numbers (FIELD lines).  The old REL lines print unnamed generators as $.k, and in F34, F35, F66
# a number-field generator and a parameter both print as $.1.
reln, fieldl, simgl = collections.defaultdict(list), collections.defaultdict(list), collections.defaultdict(list)
for RN in (D + '/rel_named.txt', '../final1122/item8/rel_named_final1122.txt'):
  if os.path.exists(RN):
    for l in open(RN):
        w = l.split(' ', 5)
        if len(w) < 6: continue
        n = 'st%03d_%s_%s' % (int(w[2]), w[3], w[4])
        tgt = {'RELN': reln, 'FIELD': fieldl, 'SIMG': simgl}.get(w[1])
        if tgt is not None: tgt[n].append(w[5].strip())
# Torsion-split pieces (split_torsion.py, stageC/<J>g<i>.m) are computed over Q(zeta_4) with the branch coordinate
# replaced by a square root: header N=4, E=(0,0,2,2), P=[[2,-2,0,0]] for st112 (stratum N=2, P=[[1,-1,0,0]]).  In
# their relations z = zeta_4 = i and the printed s1 is u1 with s1(stratum) = u1^2 (found 11-21 by
# check_appendix_relations.py: read with the stratum's z = -1 they fail the Hilbert test).
SPLIT = {n: (4, 2) for n in ('st112_222_8g1', 'st112_222_8g2', 'st112_222_10g1', 'st112_222_10g2')}
# Normal forms (2026-11-28, normal_forms/README.md): 27 maximal families are printed in a normal form (eigenbasis of the
# canonical endomorphism N_a of the 2-dim eta-eigenspace + torus normalisation, or torus normalisation alone when the
# eigenvalues of eta are distinct) instead of the stage-C generic point.  Coordinates: s1, s2 (stratum parameters),
# u1 (s1 = u1^2), lam (eigenvalue of N_a), mu, alpha, beta, gamma (torus invariants); #coordinates = family dim,
# #non-branch coordinates = moduli.  Exact certificate: normal_forms/make_nfcert.py (g(p).A(p) = NF(X(p)) identically
# over the function field of the generic point, X dominant); the generic relations it starts from are kept in
# normal_forms/generic_relations.txt.
NFF = 'normal_forms/nf_spec.json'
NFS = json.load(open(NFF)) if os.path.exists(NFF) else {}
def nfspec(n): return NFS.get(label.get(n, ''))
def nf_smono(e):   # 'C_s1' | 'C_u1^2' | '-1/C_lam^4' -> (sign, coordinate, exponent)
    m = re.fullmatch(r'(-?)(1/)?C_(\w+)(\^(\d+))?', e)
    return (-1 if m.group(1) else 1, m.group(3), int(m.group(5) or 1) * (-1 if m.group(2) else 1))
def nf_notes(n):
    sp = nfspec(n)
    out = [x for x in field_info0(n) if x.startswith('r') and sp['uses_r']]
    out += ['%s = %s' % (sj, e.replace('C_', '')) for sj, e in sorted(sp['s_expr'].items()) if e and e != 'C_' + sj]
    if sp['coords']:
        out.append('normal form, coordinates %s (branch: %s; moduli: %s)' % (', '.join(sp['coords']),
                   ', '.join(sp['branch']) or 'none', ', '.join(sp['moduli_coords']) or 'none'))
    else:
        out.append('normal form, rigid (no coordinates)')
    return out
def field_info(n):
    return nf_notes(n) if nfspec(n) else field_info0(n)
def field_info0(n):
    if n in SPLIT: return ['z^2 + 1 = 0', 's1 = u1^2']
    out = []
    for f in fieldl.get(n, []):
        m = re.match(r'(\w+) : (.*) = 0 over', f)
        out.append('%s = 0' % m.group(2).replace('$.1', m.group(1)))
    return out + [x for x in simgl.get(n, []) if not re.match(r'(s\d+) = \1$', x)]
def relations(n):
    if nfspec(n): return nfspec(n)['text']
    if n in SPLIT: return [re.sub(r'\bs1\b', 'u1', x) for x in relations0(n)]
    return relations0(n)
def relations0(n):
    if len(reln.get(n, [])) >= 6: return reln[n][-6:]
    for d in ('stageC', 'stageRC', 'stageK', 'stageKSp'):     # stageKSp: a random specialisation of the generic point
        r = rel.get((n, d), [])
        if len(r) >= 6: return r[-6:]
    return []

# ---------------------------------------------------------------- write
def wcsv(name, rows, fields=None):
    fields = fields or list(rows[0].keys())
    with open(os.path.join(OUT, name), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction='ignore'); w.writeheader(); w.writerows(rows)
wcsv('strata.csv', strata_rows)
wcsv('combos.csv', [dict(stratum=sid, combo=k, status=v) for sid in sorted(S) for k, v in strat_combo[sid].items()])
wcsv('components.csv', comp_rows)
FF = ['label', 'family', 'stratum', 'rank', 'N', 'combo', 'members', 'galois_class', 'twist_class', 'n_coeffs', 'family_dim',
      'moduli', 'HH2', 'KSrank', 'KS', 'maximal', 'certificate', 'domain', 'in_closure_of', 'resolved', 'known', 'stratum_status', 'hilbert_deg']
wcsv('families.csv', [fam_rows[f] for f in sorted(fam_rows, key=key)], FF)
mrows = []
for f in mlist:
    r = dict(fam_rows[f]); r['galois_label'] = glabel[r['galois_class']]; r['twist_label'] = tlabel[r['twist_class']]
    s = S[r['stratum']]; r['eta'] = eta_str(s)
    r['relations'] = ' ; '.join(relations(f))
    mrows.append(r)
wcsv('maximal_families.csv', mrows, ['label', 'family', 'stratum', 'rank', 'eta', 'combo', 'members', 'galois_label', 'twist_label',
     'n_coeffs', 'family_dim', 'moduli', 'HH2', 'KSrank', 'certificate', 'domain', 'hilbert_deg', 'known', 'stratum_status', 'relations'])
excl = [r for r in strata_rows if r['status'] == 'EXCLUDED']
wcsv('excluded_strata.csv', excl, ['stratum', 'rank', 'N', 'e', 'P', 'n_coeffs', 'combos', 'n_candidates', 'n_families', 'n_maximal', 'note'])
wcsv('unclassified_components.csv', uncl, ['component', 'stratum', 'combo', 'dim', 'zero', 'combo_status', 'stageC', 'hilbert_deg', 'TG2'])
with open(os.path.join(OUT, 'maximal_relations.txt'), 'w') as fh:
    fh.write('# Generic relations of the maximal families (stage C generic point).  x1..x4 the generators, z = primitive N-th\n'
             '# root of unity unless a line "z^2 + 1 = 0" says otherwise,\n'
             '# s_j the branch coordinates of the stratum, u_j with s_j = u_j^L where the generic point needs\n'
             '# roots of the s_j (line "s1 = u1^2"), p_k the free parameters of the generic point, r, a adjoined algebraic\n'
             '# numbers (line "r^2 + 1 = 0": r is one root; its conjugates give the Galois-conjugate families).\n'
             '# Families with a line "normal form, coordinates ..." are printed in a normal form instead (normal_forms/):\n'
             '# coordinates s1, s2 (stratum parameters), u1 (s1 = u1^2), lam (eigenvalue of N_a), mu, alpha, beta, gamma;\n'
             '# a line "s1 = <expr>" gives the stratum parameter in the coordinates.  The normal form is isomorphic to the\n'
             '# generic point (exact, normal_forms/make_nfcert.py); its relation space is NOT the stage-C one.\n')
    for r in mrows:
        fh.write('\n%s  %s  stratum %d  %s  combo %s  certificate %s\n' % (r['label'], r['family'], r['stratum'], r['eta'], r['combo'], r['certificate'] or 'NONE'))
        for x in field_info(r['family']): fh.write('  # ' + x + '\n')
        for x in relations(r['family']): fh.write('  ' + x + '\n')

# ---------------------------------------------------------------- summary + LaTeX
nst = collections.Counter(r['status'] for r in strata_rows)
summary = dict(strata=len(S), strata_status=dict(nst), components_stageB=len([r for r in comp_rows if not r['stageB'].startswith('PIECE')]),
    final=dict(collections.Counter(r['final'].split(':')[0] for r in comp_rows)),
    candidate_components=len(cand), families=len(fam), maximal=len(mlist), maximal_galois=len(glabel), maximal_twist=len(tlabel),
    maximal_certified=sum(1 for r in mrows if r['certificate']), maximal_uncertified=[r['family'] for r in mrows if not r['certificate']],
    maximal_known=sum(1 for r in mrows if r['known']),
    maximal_domain=sum(1 for r in mrows if r['domain']), maximal_domain_types=dict(collections.Counter(r['domain'] for r in mrows if r['domain'])),
    closure_links=sum(1 for f in fam_rows.values() if not f['maximal'] and f['resolved']), resolved=len(res & set(fam)), unresolved=sorted(set(fam) - res),
    unclassified_in_computed_strata=[r['component'] for r in uncl],
    maximal_in_excluded_strata=[r['family'] for r in mrows if r['stratum_status'] == 'EXCLUDED'])
json.dump(summary, open(os.path.join(OUT, 'summary.json'), 'w'), indent=1)
tex = lambda s: str(s).replace('_', r'\_')
def eta_tex(s):
    # eta_i = zeta_N^{e_i} prod_j s_j^{P[j][i]}  (s_j: coordinates of the stratum's torus)
    out = []
    for i in range(4):
        t = []
        if s['e'][i]: t.append('\\zeta_{%d}%s' % (s['N'], '' if s['e'][i] == 1 else '^{%d}' % s['e'][i]))
        for j, p in enumerate(s['P']):
            if p[i]: t.append('s_{%d}%s' % (j + 1, '' if p[i] == 1 else '^{%d}' % p[i]) if len(s['P']) > 1 else 's%s' % ('' if p[i] == 1 else '^{%d}' % p[i]))
        out.append(''.join(t) or '1')
    return '$(' + ','.join(out) + ')$'
def eta_tex_nf(s, sp):
    # eta of the stratum with each s_j replaced by its expression in the normal-form coordinates
    mono = {('s%d' % (j + 1)): nf_smono(sp['s_expr']['s%d' % (j + 1)]) for j in range(len(s['P']))}
    out = []
    for i in range(4):
        sign, pw = 1, collections.OrderedDict()
        for j, p in enumerate(s['P']):
            if p[i]:
                sg, c, k = mono['s%d' % (j + 1)]
                sign *= sg ** (p[i] % 2); pw[c] = pw.get(c, 0) + k * p[i]
        t = ''
        if s['e'][i]: t += '\\zeta_{%d}%s' % (s['N'], '' if s['e'][i] == 1 else '^{%d}' % s['e'][i])
        for c, k in pw.items():
            if k: t += rel_tex(c) + ('' if k == 1 else '^{%d}' % k)
        out.append(('-' if sign < 0 else '') + (t or '1'))
    return '$(' + ','.join(out) + ')$'
def nf_here(n):
    sp = nfspec(n)
    co = lambda L: ', '.join(rel_tex(c) for c in L)
    parts = [rel_tex(x) for x in field_info0(n) if x.startswith('r') and sp['uses_r']]
    parts += ['%s = %s' % (rel_tex(sj), rel_tex(e.replace('C_', ''))) for sj, e in sorted(sp['s_expr'].items()) if e and e != 'C_' + sj]
    head = 'Here $' + '$, $'.join(parts) + '$; normal form' if parts else 'Here: normal form'
    if not sp['coords']: return head + ', rigid (no coordinates).'
    t = head + (' in the coordinate $%s$' if len(sp['coords']) == 1 else ' in the coordinates $%s$') % co(sp['coords'])
    b, m = sp['branch'], sp['moduli_coords']
    t += ' (%s)' % '; '.join(x for x in [('branch $%s$' % co(b)) if b else '', (('modulus $%s$' if len(m) == 1 else 'moduli $%s$') % co(m)) if m else ''] if x)
    return t + '.'
def rel_tex(x):
    x = re.sub(r'\$\.(\d+)', r't_{\1}', x)
    x = re.sub(r'\bx(\d)', r'x_\1', x)
    x = re.sub(r'\bs(\d)', r's_\1', x)
    x = re.sub(r'\bu(\d)', r'u_\1', x)
    x = re.sub(r'\bp(\d)', r'p_\1', x)
    x = re.sub(r'\bz\b', r'\\zeta', x)
    x = re.sub(r'\b(lam|mu|alpha|beta|gamma|delta)\b', lambda m: '\\lambda' if m.group(1) == 'lam' else '\\' + m.group(1), x)
    x = re.sub(r'\^(\d{2,})', r'^{\1}', x)            # braces on multi-digit exponents
    x = x.replace('*', '\\,').replace('+ -', '- ')   # thin space between factors
    return re.sub(r'(^|[\s(+-])1\\,(?=[A-Za-z\\(])', r'\1', x)
# macro names as used in the paper (v39); values computed here, never by hand
_famC = [f for f in fam_rows.values() if f['stratum_status'] == 'COMPLETE']
_maxC = [f for f in _famC if f['maximal']]
_srank = collections.Counter(s['rank'] for s in S.values())
_weights = set(tuple(w) for s in S.values() for w in s['T'])
with open(os.path.join(OUT, 'tex/macros.tex'), 'w') as fh:
    for k, v in [('NumWeights', len(_weights)), ('NumStrata', len(S)),
                 ('NumStrataRankOne', _srank[1]), ('NumStrataRankTwo', _srank[2]), ('NumStrataRankThree', _srank[3]),
                 ('NumStrataRankFour', _srank[4]),
                 ('NumStrataComplete', nst['COMPLETE']), ('NumStrataU', nst['COMPLETE_UNCERTIFIED']), ('NumStrataE', nst['EXCLUDED']),
                 ('NumCompsB', summary['components_stageB']),
                 ('NumCompsFinal', sum(1 for r in comp_rows if not r['final'].startswith('SPLIT'))),
                 ('NumCandComps', len(cand)), ('NumFamilies', len(fam)),
                 ('NumFamiliesGal', len({cand[f]['galois'] for f in fam})),
                 ('NumFamiliesCert', len(_famC)), ('NumFamiliesCertGal', len({f['galois_class'] for f in _famC})),
                 ('NumUnclassCert', sum(1 for r in uncl if strat_status(r['stratum']) == 'COMPLETE')),
                 ('NumUnclass', len(uncl)),
                 ('NumCertified', sum(1 for f in fam_rows.values() if f['certificate'])),
                 ('NumUncertified', sum(1 for f in fam_rows.values() if not f['certificate'])),
                 ('NumUnresolved', len(set(fam) - res)),
                 ('NumMaximal', len(mlist)), ('NumMaximalGal', len(glabel)), ('NumMaximalTwist', len(tlabel)),
                 ('NumMaximalCert', summary['maximal_certified']), ('NumMaximalUncert', len(summary['maximal_uncertified'])),
                 ('NumMaximalKnown', summary['maximal_known']),
                 ('NumMaxThm', len(_maxC)), ('NumMaxThmGal', len({f['galois_class'] for f in _maxC})),
                 ('NumMaxThmReg', sum(1 for f in _maxC if f['certificate'])),
                 ('NumClosureExact', sum(1 for f in _famC if not f['maximal'] and f['resolved'])),
                 ('NumMaximalDomain', summary['maximal_domain']), ('NumClosureLinks', summary['closure_links']),
                 ('NumMaximalSkewPoly', sum(1 for r in mrows if 'skew' in r['domain']))]:
        fh.write('\\newcommand{\\%s}{%d}\n' % (k, v))
with open(os.path.join(OUT, 'tex/tab_excluded.tex'), 'w') as fh:
    fh.write('\\begin{longtable}{rrll}\n\\toprule\nstratum & rank & $\\eta$ & combinations\\\\\n\\midrule\\endhead\n'
             '\\multicolumn{4}{l}{$\\mathcal{E}$: some rank combination not decomposed}\\\\\n')
    for r in excl:
        un = [k for k, v in strat_combo[r['stratum']].items() if v in ('NOT_COMPUTED', 'PARTIAL')]
        fh.write('%d & %d & %s & %s\\\\\n' % (r['stratum'], r['rank'], eta_tex(S[r['stratum']]), ', '.join(
                 ('$(%s)$' % ','.join(k)) + ('$^\\ast$' if strat_combo[r['stratum']][k] == 'PARTIAL' else '') for k in un)))
    fh.write('\\midrule\n\\multicolumn{4}{l}{$\\mathcal{U}$: exact primes, completeness checked modulo primes}\\\\\n')
    for r in [r for r in strata_rows if r['status'] == 'COMPLETE_UNCERTIFIED']:
        un = [k for k, v in strat_combo[r['stratum']].items() if v == 'COMPLETE_UNCERTIFIED']
        fh.write('%d & %d & %s & %s\\\\\n' % (r['stratum'], r['rank'], eta_tex(S[r['stratum']]),
                 ', '.join('$(%s)$ (mod $p$)' % ','.join(k) for k in un)))
    fh.write('\\bottomrule\n\\caption{The set $\\mathcal{E}$ of excluded strata (\\NumStrataE{} of \\NumStrata): rank combinations whose '
             'fibre was not decomposed ($^\\ast$: decomposed only off the torus); and the set $\\mathcal{U}$ (\\NumStrataU{} strata): '
             'combinations decomposed into exact primes whose completeness was checked only modulo primes.}\\label{tab:excluded}\n\\end{longtable}\n')
with open(os.path.join(OUT, 'tex/tab_maximal.tex'), 'w') as fh:
    fh.write('{\\scriptsize\\setlength{\\tabcolsep}{2pt}\n\\sloppy\\begin{longtable}{lllrrrrllp{3.3cm}}\n\\toprule\nfamily & component & stratum & \\#coeff & dim & moduli & $\\HH^2$ & '
             'certificate & Gal./tw. & known\\\\\n\\midrule\\endhead\n')
    for r in mrows:
        fh.write('$%s_{%s}$ & \\texttt{%s} & %d (c%s)%s & %d & %s & %s & %s & %s & %s/%s & %s\\\\\n' % (
            r['label'][0], r['label'][1:], tex(r['family']), r['stratum'], r['combo'],
            '$^\\dagger$' if r['stratum_status'] == 'COMPLETE_UNCERTIFIED' else ('$^\\ddagger$' if r['stratum_status'] == 'EXCLUDED' else ''),
            r['n_coeffs'], r['family_dim'], r['moduli'], r['HH2'], r['certificate'] or '--',
            r['galois_label'], r['twist_label'], tex(r['known'].replace(' ', ', ')) if r['known'] else '--'))
    fh.write('\\bottomrule\n\\caption{The \\NumMaximal{} maximal families (\\NumMaximalGal{} up to Galois conjugation, \\NumMaximalTwist{} '
             'up to twisting by automorphisms); \\NumMaximalCert{} have a certificate of regularity. '
             '$^\\dagger$: stratum complete with a probabilistic covering check; $^\\ddagger$: found in an excluded stratum. '
             'Relations: Appendix~\\ref{app:relations}.}\\label{tab:maximal}\n\\end{longtable}}\n')
FT = lambda f: '$F_{%s}$' % label[f][1:]
OUTCOME = {  # final1122 item 3: the components that were unclassified in status_1024 (no dates in generated paper text)
 'st095_2211_9': ('candidate', 'Ore, normal element; in the closure of %s (exact)' % FT('st007_111111_2')),
 'st096_2211_20': ('candidate', 'Ore, normal element; in the closure of %s (exact)' % FT('st003_111111_2')),
 'st096_2211_21': ('candidate', 'Ore, normal element; in the closure of %s (exact)' % FT('st003_111111_2')),
 'st096_2211_22': ('dead', 'Hilbert: $\\dim A_3 = 22$ at the generic point'),
 'st110_2220_6': ('dead', 'two generators $x_1, x_2$ (exact on the prime)'),
 'st111_222_19': ('dead', 'two generators $x_2, x_3$ (exact on the prime)'),
 'st111_222_21': ('dead', 'two generators $x_2, x_3$ (exact on the prime)'),
 'st117_222_2': ('maximal', '%s, KS component at a smooth point; Ore (normal form)' % FT('st117_222_2')),
}
if OVR:
    with open(os.path.join(OUT, 'tex/tab_formerly_unclassified.tex'), 'w') as fh:
        fh.write('\\begin{tabular}{lrll}\n\\toprule\ncomponent & dim & outcome & test / certificate\\\\\n\\midrule\n')
        for n, (o, t) in OUTCOME.items():
            d = next((r['dim'] for r in comp_rows if r['component'] == n), '')
            fh.write('\\texttt{%s} & %s & %s & %s\\\\\n' % (tex(n), d, o, t))
        fh.write('\\bottomrule\n\\end{tabular}\n')
with open(os.path.join(OUT, 'tex/tab_unclassified.tex'), 'w') as fh:
    fh.write('\\begin{tabular}{lrll}\n\\toprule\ncomponent & dim & stage C & two-generator test\\\\\n\\midrule\n')
    for r in uncl:
        fh.write('\\texttt{%s} & %s & %s & %s\\\\\n' % (tex(r['component']), r['dim'], tex(r['stageC']), tex(r['TG2']) or '--'))
    fh.write('\\bottomrule\n\\end{tabular}\n')
with open(os.path.join(OUT, 'tex/app_relations.tex'), 'w') as fh:
    for r in mrows:
        sp = nfspec(r['family'])
        fh.write('\\paragraph{$%s_{%s}$ (\\texttt{%s})} stratum %d, $\\eta=%s$, combination $(%s)$, certificate: %s.\n' % (
            r['label'][0], r['label'][1:], tex(r['family']), r['stratum'], (eta_tex_nf(S[r['stratum']], sp) if sp else eta_tex(S[r['stratum']]))[1:-1],
            ','.join(r['combo']), r['certificate'] or 'none'))
        if sp:
            fh.write(nf_here(r['family']) + '\n')
        else:
            fi = field_info(r['family'])
            if fi: fh.write('Here $' + '$, $'.join(rel_tex(x) for x in fi) + '$.\n')
        fh.write('\\begin{enumerate}[label=(\\roman*),nosep]\n')
        rl = [rel_tex(x) for x in relations(r['family'])]
        fh.write(''.join('\\item $%s$\n' % x for x in rl) + '\\end{enumerate}\n')
print(json.dumps(summary, indent=1))
