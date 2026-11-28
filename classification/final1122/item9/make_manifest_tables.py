"""final1122 item 9 (v39 handoff, section 4): manifest tables, read from the logs only.
  domain_certificates.{csv,md}: the generic-point domain certificates (80 since 11-28) of the maximal families + the 3 at-a-point DOM
      certificates (st120_222_6/48, st117_222_28): weight vector / basis change, resulting Ore structure, base
      (regularity) certificate, field.
  bigalois_tests.{csv,md}: every bi-Galois run [HNVVW]: field, exact input point, degree cutoff, #GB, time, status.
usage: python3 make_manifest_tables.py   (from final1122/item9)"""
import csv, glob, os, re, json
H = os.path.dirname(os.path.abspath(__file__)); F = os.path.join(H, '..'); PD = os.path.join(H, '..', '..', 'paper_data')
lab = lambda s: 'st%03d_%s_%s' % (int(s[0]), s[1], s[2])
mx = {r['family']: r for r in csv.DictReader(open(os.path.join(PD, 'maximal_families.csv')))}
fam = {r['family']: r for r in csv.DictReader(open(os.path.join(PD, 'families.csv')))}
# field of the generic point, from maximal_relations.txt (N, adjoined roots, parameters)
fld, cur, txt = {}, None, {}
for line in open(os.path.join(PD, 'maximal_relations.txt')):
    m = re.match(r'(F\d+)\s+(\S+)\s+stratum', line)
    if m: cur = m.group(2); txt[cur] = []; continue
    if cur and line.strip(): txt[cur].append(line.strip())
# families printed in normal form: the certificates below are at the stage-C generic point, whose relations are kept in
# classify/normal_forms/generic_relations.txt (same format); their field is read from there
for line in open(os.path.join(H, '..', '..', 'classify', 'normal_forms', 'generic_relations.txt')):
    m = re.match(r'(F\d+)\s+(\S+)\s+stratum', line)
    if m: cur = m.group(2); txt[cur] = []; continue
    if line.startswith('#'): cur = None
    if cur and line.strip(): txt[cur].append(line.strip())
for f, L in txt.items():
    N = re.search(r'N=(\d+)', mx[f]['eta']).group(1)
    alg = [x[2:] for x in L if x.startswith('# ')]
    body = ' '.join(L)
    ps = sorted({int(x) for x in re.findall(r'\bp(\d+)', body)}); ss = sorted(set(re.findall(r'\b([su]\d?)\b', body)))
    gen = ', '.join(ss + ['p%d' % i for i in ps])
    fld[f] = 'Q(z_%s)%s(%s)' % (N, '[' + '; '.join(alg) + ']' if alg else '', gen)
def ore(s):
    m = re.search(r"lam=\[ ([\d, ]+) \] (x\d) (A|Aop) ore\[delta0=(\w+) B'\(3\):(\w+)", s)
    if not m: return None
    lam, x, side, d0, base = m.groups()
    st = "B = B'[%s; sigma%s]%s, B' regular of dim 3 (%s)" % (x, '' if d0 == 'true' else ', delta', '' if side == 'A' else ' (for A^op)',
         'ATV nondegenerate' if base.startswith('atv') else 'QGB')
    return lam.replace(' ', ''), st
rows = []
def verdicts(pat):
    out = {}
    for fn in sorted(glob.glob(os.path.join(F, pat))):
        for line in open(fn, errors='replace'):
            m = re.match(r'(DOMGENVERDICT|DOMVERDICT) (\d+) (\d+) (\S+) (\S+)(.*)', line)
            if m and m.group(5) != 'DOM_FAIL':
                out.setdefault(lab(m.group(2, 3, 4)), (m.group(5), line.strip(), os.path.relpath(fn, F)))
    return out
# certificates found on the normal forms (classify/normal_forms/battery; the file name F<n>_... carries the current
# Appendix-B label -- the F86/F91 logs of 11-28 print the pre-merge labels F87NF/F92NF inside)
NFB = os.path.join(H, '..', '..', 'classify', 'normal_forms', 'battery')
byl = {r['label']: f for f, r in mx.items()}
def nf_verdicts(pat):
    out = {}
    for fn in sorted(glob.glob(os.path.join(NFB, pat))):
        for line in open(fn, errors='replace'):
            m = re.match(r'DOMGENVERDICT (F\d+)NF (\S+)(.*)', line)
            if m and m.group(2) != 'DOM_FAIL':
                rest = open(fn, errors='replace').read(); i = rest.index(line)
                full = ' '.join(' '.join(rest[i:].split('\n')[:3]).split())     # the verdict line wraps
                out[byl[os.path.basename(fn).split('_')[0]]] = (m.group(2), full, os.path.relpath(fn, F))
    return out
skew = verdicts('item5/skew/*.log'); skew.update({f: v for f, v in nf_verdicts('*_skew.m.log').items() if f not in skew})
nfd = nf_verdicts('*_dom.m.log')
NFS = json.load(open(os.path.join(H, '..', '..', 'classify', 'normal_forms', 'nf_spec.json')))
g3 = verdicts('item5/jobs/*.log'); g6 = verdicts('item5/jobs6/*.log'); ne = verdicts('item5/negen/*.log')
pt = verdicts('item2/jobs*/*.dom.log')
negz = {}
for fn in glob.glob(os.path.join(F, 'item5/negen/*.log')):
    s = open(fn).read(); m = re.search(r'NEGEN (\d+) (\S+) (\S+) found=true k,l=<(\d+), (\d+)> z=\[(.*?)\]', s, re.S)
    if m: negz[lab(m.group(1, 2, 3))] = (m.group(4), m.group(5), ','.join(x.strip() for x in m.group(6).split(',')))
for f in sorted(mx, key=lambda f: int(mx[f]['label'][1:])):
    src = g3.get(f) or g6.get(f) or ne.get(f) or nfd.get(f)
    if not src: continue
    v, line, log = src; lam, st = ore(line)
    if lam == '0,0,0,0': kind, change = 'Ore extension itself (lambda = 0)', '--'
    elif f in negz:
        k, l, z = negz[f]; kind = 'Ore degeneration after normal-element basis change'
        change = 'x%s := z = [%s] (normal element, x%s + t x%s); lambda = (%s)' % (l, z, k, l, lam)
    else: kind, change = 'Ore degeneration', 'lambda = (%s)' % lam
    sk = skew.get(f)
    rows.append(dict(label=mx[f]['label'], family=f, where='generic point', kind=kind, weight_or_basis_change=change,
        structure=st + ('; also gr A = O_q (skew polynomial, %s)' % sk[2] if sk else ''), base_certificate=mx[f]['certificate'] or 'none',
        field=fld[f] if f not in nfd or g3.get(f) or g6.get(f) or ne.get(f) else 'normal form over Q(z_%s)(%s)' % (re.search(r'N=(\d+)', mx[f]['eta']).group(1), ', '.join(NFS[mx[f]['label']]['coords'])), log=log))
for f in ['st120_222_6', 'st120_222_48', 'st117_222_28']:
    v, line, log = pt[f]; lam, st = ore(line)
    pts = sorted({re.search(r'point (\S+)', l).group(1) for fn in glob.glob(os.path.join(F, 'item2/jobs*/%s.*dom.log' % f)) for l in open(fn) if l.startswith('DOM ')})
    rows.append(dict(label='-', family=f, where='exact point (Thm 8.3.1 + Lemma 8.6.1)', kind='Ore degeneration (DOM)', weight_or_basis_change='lambda = (%s)' % lam,
        structure=st, base_certificate='Ore degeneration (this certificate); K at the generic point', field='Q(z_%s) at the integer points %s' % (fam[f]['N'], ' ; '.join(pts)), log=log))
K = list(rows[0].keys())
with open(os.path.join(H, 'domain_certificates.csv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, K); w.writeheader(); w.writerows(rows)
with open(os.path.join(H, 'domain_certificates.md'), 'w') as fh:
    fh.write('# Domain certificates (generated by `make_manifest_tables.py` from the logs)\n\n'
             'Generic point: %d maximal families, exact over the field of the generic point. At a point: %d (DOM, separate).\n'
             'z_N = primitive N-th root of unity; s, u: stratum coordinates; p_i: parameters of the generic point; in the basis\n'
             'changes, $.i is the i-th generator of the function field F_t as printed by Magma.\n'
             'The structure column: in_lambda(R) generates B = gr_lambda A, an Ore extension of a regular algebra B\' of dimension 3;\n'
             'then A is a noetherian domain by Lemma 8.5.1. "also gr A = O_q": a second, skew-polynomial degeneration (skew/).\n\n'
             % (sum(r['where'] == 'generic point' for r in rows), sum(r['where'] != 'generic point' for r in rows)))
    fh.write('| ' + ' | '.join(K) + ' |\n|' + '---|' * len(K) + '\n')
    for r in rows: fh.write('| ' + ' | '.join(str(r[k]).replace('|', '/') for k in K) + ' |\n')
# ---- bi-Galois
gl = []
for fn in sorted(glob.glob(os.path.join(F, 'hopf/jobs/*.gl.log'))):
    s = open(fn, errors='replace').read(); j = os.path.basename(fn).split('.')[0]
    m = re.search(r'GLVERDICT \S+ \S+ \S+ (\S+) field=(\S+) degree=(\d+) #GB=(\d+) time=(\S+)s', s)
    p = re.search(r'SPECPOINT \S+ \S+ \S+ (\[\*.*?\*\])', s, re.S)
    pot = re.search(r'GLPOT .*?#terms=(\d+)', s)
    lastdeg = re.findall(r'HOPF degree (\d+): GB size (\d+) \((\S+)s\)', s)
    if m: st, f_, d, n, t = m.groups()
    else:
        dimw = re.search(r'GLPOT \S+ \S+ \S+ p=(\d+) dim\(R V V cap V R V cap V V R\)=(\d+)', s)
        if dimw and dimw.group(2) != '1':
            st, f_, (d, n, t) = 'not applicable: dim(RVV cap VRV cap VVR) = %s, so A^! is not Frobenius (dead)' % dimw.group(2), 'GF(%s)' % dimw.group(1), ('-', '-', '-')
        else: st, f_, (d, n, t) = 'TIMEOUT (no verdict)', 'GF(p)', (lastdeg[-1] if lastdeg else ('-', '-', '-'))
    gl.append(dict(object=j, label=fam.get(j, {}).get('label', '') or '-', field=f_ + ' (reduction of the exact point via a degree-1 prime)',
        exact_point=re.sub(r'\s+', ' ', p.group(1)) if p else '-', potential_terms=pot.group(1) if pot else '-',
        degree_cutoff=d, GB_size=n, time_s=t, status=st + ('' if st.startswith('not applicable') else ' (mod p screen)'), log='hopf/jobs/' + os.path.basename(fn)))
K = list(gl[0].keys())
with open(os.path.join(H, 'bigalois_tests.csv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, K); w.writeheader(); w.writerows(gl)
with open(os.path.join(H, 'bigalois_tests.md'), 'w') as fh:
    fh.write('# Bi-Galois test [HNVVW] runs (generated by `make_manifest_tables.py` from final1122/hopf/jobs)\n\n'
             'Exact input point: the integer values (SPECPOINT) of the parameters of the generic point, chosen by `spec_block.m` with seed s1;\n'
             'the GB is computed over GF(p) after reducing that exact point. A 1 in the GB would be rechecked exactly; none appeared.\n\n')
    fh.write('| ' + ' | '.join(K) + ' |\n|' + '---|' * len(K) + '\n')
    for r in gl: fh.write('| ' + ' | '.join(str(r[k]).replace('|', '/') for k in K) + ' |\n')
print(len(rows), 'domain rows;', len(gl), 'bi-Galois rows')
