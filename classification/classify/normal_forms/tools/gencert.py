# python3 gencert.py FAM -> cert/FAM.m : EXACT generic-point certificate of the normal form (Magma, m2box).
#   Over the function field F of the family's free parameters (after the substitution used for the fits):
#   g(p) . A(p) = NF(X(p)) for an explicit g(p) in GL4(F-bar) (eigenbasis of N_a + torus), checked by equality of
#   ALL torus invariants of the canonical forms of both sides; X(p) = the coordinates as elements of F;
#   Jacobian rank of X(p) = number of coordinates (=> dominant: the normal form is generic on the family);
#   eta: each stratum parameter s_j equals the stated expression in the coordinates.
# Spec of each family: final_runs.txt (FAM a flags) + fresh/FAM.m (field, pair, sidx) + fresh/FAM.m.log (normalisers, fit)
# + SUBST below (reparametrisation used for square discriminants) + HAND (hand-written forms F92, F87).
import re, sys, json
lab = sys.argv[1]
runs = {l.split()[0]: l.split()[1:] for l in open('final_runs.txt') if l.strip()}
a, fl = int(runs[lab][0]), runs[lab][1]
flags = [] if fl == '-' else [fl]
SUBST = {'F82': 'p4=L^2*p6', 'F30': 'p3=L^2*p1', 'F83': 'u1=-z/L^2', 'F84': 'u1=-z/L^2', 'F81': 'p5=((p6-p8)^2-L^2)/(4*p7)',
         'F60': 'p3=((p4+p5)^2/4-L^2)/p6', 'F88': 'p4=((p5+p6)^2/4-L^2)/p7', 'F89': 'p2=((p3+p4)^2/4-L^2)/p5',
         'F85': 'p2=((p1*p5-p3*p7)/(p5*L^2)-p1*p5^2+2*p3*p5*p7)/p7^2'}
txt = open(lab + '.m2').read()
params = eval(re.search(r'famParams = (\{.*\});', txt).group(1).replace('{', '[').replace('}', ']'))
rels = re.search(r'famRels = \(\) -> \{\n(.*)\n\};', txt, re.S).group(1).split(',\n')
fm = open('fresh/%s.m' % lab).read().split('\n')
field = '\n'.join(fm[:3])
pair = re.search(r'^pair := (\[.*\]);', '\n'.join(fm), re.M).group(1)
sidx = eval(re.search(r'^sidx := (\[.*\]);', '\n'.join(fm), re.M).group(1))
log = open('fresh/%s.m.log' % lab).read()
if '\nFIT' not in log: log = open({'F35': 'batch/F35_a1u.m.log'}[lab]).read()   # F35: fresh run hit the sqrt branch, see README
Sn = re.search(r'normalisers (\[.*\])', log).group(1)

# ---- free variables of the function field
free = [p for p in params]
sub = {}
if lab in SUBST:
    k, ex = SUBST[lab].split('=', 1); sub[k] = ex; free.remove(k); free.append('L')
if 'u1' in params: sub['s1'] = 'u1^2'
if 'usq' in flags: free[free.index('s1')] = 'u'; sub['s1'] = 'u^2'

# ---- coordinates and normal form rows from the (first) fit of the fresh log
L = log.split('\n')
rows = {}; piv = {}
for l in L:
    m = re.match(r'\s+row (\d+) \((x\dx\d)\): (x\dx\d) coeff (.*)$', l)
    if m:
        r, pv, mon, c = int(m.group(1)), m.group(2), m.group(3), m.group(4)
        piv[r] = pv; rows.setdefault(r, []).append([mon, c])
i0 = next(i for i, l in enumerate(L) if l.startswith('FIT'))
hdr = L[i0]; j = i0
while not hdr.rstrip().endswith(':'):
    j += 1; hdr += L[j]
sp = eval(re.search(r's-params (\[[^\]]*\])', hdr).group(1).replace(' ', '') or '[]')
lam = 'lambda true' in hdr
invc = [(int(r), mon) for r, mon in re.findall(r'<(\d+), "(x\dx\d)">', hdr)]
mcol = lambda mon: 4 * (int(mon[1]) - 1) + int(mon[3])
names, defs = [], []
if 'nos' not in flags:
    for i in sp:
        nm = 'u' if 'usq' in flags else params[i - 1]
        names.append(nm); defs.append(nm)
if lam and 'nolam' not in flags:
    names.append('lam'); defs.append('evF[1]')
letters = iter('abcdefgh'); inv_names = {}
for r, mon in invc:
    nm = next(letters); names.append(nm); defs.append('Iv(%d, %d)' % (r, mcol(mon))); inv_names[(r, mon)] = nm
fits = {}
for l in L[j + 1:]:
    m = re.match(r'\s+row (\d+) (x\dx\d) = \((.*)\)/\((.*)\)$', l)
    if not m: break
    def sb(e): return re.sub(r'\$\.(\d+)', lambda mm: 'C_' + names[int(mm.group(1)) - 1], e)
    fits[(int(m.group(1)), m.group(2))] = '(%s)/(%s)' % (sb(m.group(3)), sb(m.group(4)))
nf = []   # list of (row, [(col, coeff expr)])
for r in sorted(rows):
    ent = [(mcol(piv[r]), '1')]
    for mon, c in rows[r]:
        if c == 'VARIES':
            c = ('C_' + inv_names[(r, mon)]) if (r, mon) in inv_names else fits[(r, mon)]
        ent.append((mcol(mon), c))
    nf.append(ent)
cdefs = list(zip(names, defs))

HAND = {}
HAND['F92'] = dict(names=['mu'], defs=['z^2*(1-z^3)*(p4*(p3 - z^3*p5) - (1-z^3)*p2*p6)/((p3-p5)*(p3 - z^3*p5))'], rows=[
    [(1, '1'), (8, '(C_mu - z^3)*C_mu'), (14, '(C_mu - z^3)*z^5')],
    [(2, '1'), (12, '-z'), (15, 'z*z^3'), (16, '-z')],
    [(3, '1'), (9, '-z'), (6, 'C_mu - z^3')],
    [(4, '1'), (13, '-z*C_mu'), (6, 'z^3*(C_mu + 1)')],
    [(5, '1'), (2, '-z*C_mu'), (16, '-z^2*C_mu*(C_mu - 1)')],
    [(7, '1'), (10, 'z^11'), (8, 'C_mu'), (14, 'z^2')]])
HAND['F87'] = dict(names=['g', 'd'], defs=['Iv(2, 11)/z', 'Iv(4, 6)'], rows=[
    [(1, 'C_g + 1'), (14, 'C_g + 1'), (8, 'z*(C_g - 1)'), (10, '2*z*C_g')],
    [(2, '1'), (11, 'z*C_g'), (12, '-1'), (15, '1'), (16, 'z - 1')],
    [(3, '1'), (9, 'z')],
    [(4, '1'), (13, '-z'), (6, 'C_d')],
    [(5, '1'), (11, '-z^2*C_g'), (12, '-z'), (15, 'z'), (16, '1')],
    [(7, '1'), (8, '1 - z'), (10, '1 - z'), (14, '-z')]])
if lab in HAND:
    cdefs = list(zip(HAND[lab]['names'], HAND[lab]['defs'])); nf = HAND[lab]['rows']

# ---- eta: stratum parameters in the coordinates (checked)
hdr0 = txt.split('\n')[0]
Pm = re.search(r'P=(\[\[.*\]\])', hdr0); Pm = eval(Pm.group(1)) if Pm else []
ETA = {'F83': {'s1': '-1/C_lam^4'}, 'F84': {'s1': '-1/C_lam^4'}, 'F35': {'s1': 'C_u^2'}}
seta = {}
for jj in range(len(Pm)):
    sj = 's%d' % (jj + 1)
    if lab in ETA and sj in ETA[lab]: seta[sj] = ETA[lab][sj]
    elif sj in [n for n, _ in cdefs]: seta[sj] = 'C_' + sj
    else: seta[sj] = None

mag = field + '\nidx := func< i, j | 4*(i-1) + j >;\npair := %s;\nload "nf_lib.m";\n' % pair
mag += 'F := RationalFunctionField(K, %d); AssignNames(~F, %s);\n' % (len(free), json.dumps(free))
mag += ''.join('%s := F.%d; ' % (v, i + 1) for i, v in enumerate(free)) + '\n'
for k, ex in sub.items():
    if k == 's1' and 'u1' in sub: continue
    mag += '%s := F!(%s);\n' % (k, ex)
if 'u1' in sub: mag += 'u1 := F!(%s);\n' % sub['u1']
if 's1' in sub: mag += 's1 := F!(%s);\n' % sub['s1']
mag += 'YS := PolynomialRing(F, 16);\n' + ' '.join('y%d%d := YS.%d;' % (i, j, 4 * (i - 1) + j) for i in range(1, 5) for j in range(1, 5)) + '\n'
mag += 'RR := [ ' + ', '.join(rels) + ' ];\n'
mag += '''M0 := EchelonForm(Matrix(F, 6, 16, [ [ MonomialCoefficient(YS!rr, YS.k) : k in [1..16] ] : rr in RR ]));
printf "%%o: rank %%o\\n", "%s", Rank(M0);
Sn := %s;
function Canon(M, ev)
  ok, Nm := NmatOf(EchelonForm(M), %d, pair);
  if not ok then return false, _, _; end if;
  Mg := EigenTransform(EchelonForm(M), pair, Nm, ev);
  S := Support(Mg);
  return true, S, TorusInvariants(Mg, S, Sn);
end function;
ok, Nm := NmatOf(M0, %d, pair);
rts := Roots(CharacteristicPolynomial(Nm));
printf "eigenvalues of N_a over F: %%o\\n", [ r[1] : r in rts ];
assert #rts eq 2;
evs := [ rts[1][1], rts[2][1] ];
function NFmat(X)
''' % (lab, Sn, a, a)
mag += ''.join('  C_%s := X[%d];\n' % (n, i + 1) for i, (n, _) in enumerate(cdefs))
mag += '  M := ZeroMatrix(F, 6, 16);\n'
for i, ent in enumerate(nf):
    for col, c in ent:
        mag += '  M[%d, %d] := %s;\n' % (i + 1, col, c)
mag += '  return M;\nend function;\n'
mag += '''done := false;
for evF in [ evs, Reverse(evs) ] do
  good := true;
  try
    okF, S, INV := Canon(M0, evF);
    Iv := func< r, c | INV[Index(S, <r, c>)] >;
    X := [ F | %s ];
    NM := NFmat(X);
  catch e
    good := false;
  end try;
  if not good then continue; end if;
  if Rank(NM) ne 6 then continue; end if;
  ok2, Nm2 := NmatOf(EchelonForm(NM), %d, pair);
  if not ok2 then continue; end if;
  ev2s := [ r[1] : r in Roots(CharacteristicPolynomial(Nm2)) ];
  if #ev2s ne 2 then continue; end if;
  for ev2 in [ ev2s, Reverse(ev2s) ] do
    try
      ok3, S2, INV2 := Canon(NM, ev2);
    catch e
      ok3 := false;
    end try;
    if ok3 and Seqset(S2) eq Seqset(S) and forall{ k : k in [1..#S] | INV2[Index(S2, S[k])] eq INV[k] } then
      printf "CERT %%o: g(p).A(p) = NF(X(p)) exactly over F (%%o torus invariants equal)\\n", "%s", #S;
      printf "coordinates X(p) = %%o\\n", X;
''' % (', '.join(d for _, d in cdefs), a, lab)
# eta check
for sj, ex in seta.items():
    if ex is None:
        mag += '      printf "ETA %s not a coordinate: %%o\\n", %s;\n' % (sj, sj)
    else:
        mag += ''.join('      C_%s := X[%d];\n' % (n, i + 1) for i, (n, _) in enumerate(cdefs))
        mag += '      printf "ETA %s = %s : %%o\\n", F!%s eq F!(%s);\n' % (sj, ex.replace('C_', ''), sj, ex)
mag += '''      // Jacobian rank of X wrt the free variables at a random rational point
      nv := Rank(F);
      Dq := func< f, i | (Derivative(Numerator(f), i)*Denominator(f) - Numerator(f)*Derivative(Denominator(f), i)) / Denominator(f)^2 >;
      J := [ [ Dq(x, i) : i in [1..nv] ] : x in X ];
      if #X eq 0 then printf "JACOBIAN rigid family (no coordinates)\\n"; end if;
      for tries in [1..(#X eq 0 select 0 else 5)] do
        pt := [ K!Random([-30..30])/Random([1..30]) : i in [1..nv] ];
        try
          Jp := Matrix(K, #X, nv, [ Evaluate(Numerator(J[r][i]), pt)/Evaluate(Denominator(J[r][i]), pt) : i in [1..nv], r in [1..#X] ]);
          printf "JACOBIAN rank %o (number of coordinates %o): %o\\n", Rank(Jp), #X, Rank(Jp) eq #X select "DOMINANT" else "NOT dominant";
          break;
        catch e
          ;
        end try;
      end for;
      done := true; break evF;
    end if;
  end for;
end for;
if not done then printf "FAILED %o\\n", "%s"; end if;
quit;
'''.replace('%s"; end if', lab + '"; end if').replace('"%s"; end if', '"' + lab + '"; end if')
open('cert/%s.m' % lab, 'w').write(mag)
json.dump(dict(fam=lab, coords=[n for n, _ in cdefs], defs=[d for _, d in cdefs], eta=seta, rows=nf, free=free, subst=sub), open('cert/%s.json' % lab, 'w'))
print(lab, 'coords', [n for n, _ in cdefs], 'eta', seta)
