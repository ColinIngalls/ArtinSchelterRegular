# python3 tnf.py FAM -> tnf/FAM.m (Magma): torus normal form of a family whose eta has 4 distinct eigenvalues
# (gauge group = the torus T^4).  Exact over the function field F of the free parameters:
#   normalisers (index-1 weight lattice) -> every other coefficient is a torus invariant I_k in F;
#   coordinates = the stratum parameters s_j (if any) + (family_dim - #s) varying invariants;
#   remaining invariants fitted on 40 specialisations, and each fit then CHECKED IDENTICALLY in F;
#   Jacobian rank of the coordinates = family_dim (dominance).
import re, sys, csv
lab = sys.argv[1]
fd = int(next(r for r in csv.DictReader(open('/home/cingalls/as-regular-project/paper_data/maximal_families.csv')) if r['label'] == lab)['family_dim'])
txt = open(lab + '.m2').read(); hdr = txt.split('\n')[0]
N = int(re.search(r'N=(\d+)', hdr).group(1))
params = eval(re.search(r'famParams = (\{.*\});', txt).group(1).replace('{', '[').replace('}', ']'))
rels = re.search(r'famRels = \(\) -> \{\n(.*)\n\};', txt, re.S).group(1).split(',\n')
CP = {1: 't-1', 2: 't+1', 3: 't^2+t+1', 4: 't^2+1', 5: 't^4+t^3+t^2+t+1', 6: 't^2-t+1', 8: 't^4+1', 10: 't^4-t^3+t^2-t+1', 12: 't^4-t^2+1'}
free = list(params)
sdefs = []
if 'u1' in params: sdefs.append(('s1', 'u1^2'))
snames = sorted(set(re.findall(r'\bs\d\b', ' '.join(rels))) | set(n for n, _ in sdefs))
if 'u1' in params: snames = ['u1'] + [x for x in snames if x != 's1']
mag = '''Qx<t> := PolynomialRing(Rationals()); fz := Factorization(%s)[1][1];
if Degree(fz) gt 1 then K<z> := NumberField(fz); else K := Rationals(); z := K!Roots(fz)[1][1]; end if;
load "nf_lib.m"; load "fit_lib.m";
F := RationalFunctionField(K, %d); AssignNames(~F, %s);
''' % (CP[N], len(free), str(free).replace("'", '"'))
mag += ''.join('%s := F.%d; ' % (v, i + 1) for i, v in enumerate(free)) + '\n'
mag += ''.join('%s := F!(%s);\n' % (n, e) for n, e in sdefs)
mag += 'YS := PolynomialRing(F, 16);\n' + ' '.join('y%d%d := YS.%d;' % (i, j, 4 * (i - 1) + j) for i in range(1, 5) for j in range(1, 5)) + '\n'
mag += 'RR := [ ' + ', '.join(rels) + ' ];\n'
mag += '''M0 := EchelonForm(Matrix(F, 6, 16, [ [ MonomialCoefficient(YS!rr, YS.k) : k in [1..16] ] : rr in RR ]));
S := Support(M0); Sn := ChooseNormalisers(M0, S);
INV := TorusInvariants(M0, S, Sn);
mon := func< c | Sprintf("x%%ox%%o", (c-1) div 4 + 1, (c-1) mod 4 + 1) >;
piv := [ Min([ c : c in [1..16] | M0[i,c] ne 0 ]) : i in [1..6] ];
printf "%s: rank %%o, normalisers %%o\\n", Rank(M0), Sn;
vary := [ k : k in [1..#S] | INV[k] notin K ];
sv := [ F | %s ];
fd := %d;
nv := Rank(F);
spec := func< f, pt | Evaluate(Numerator(f), pt) / Evaluate(Denominator(f), pt) >;
PTS := [];
while #PTS lt 40 do
  pt := [ K!Random([-40..40])/Random([1..40]) : i in [1..nv] ];
  try
    vals := [ spec(f, pt) : f in sv cat [ INV[k] : k in vary ] ];
    Append(~PTS, pt);
  catch e ; end try;
end while;
Dq := func< f, i | (Derivative(Numerator(f), i)*Denominator(f) - Numerator(f)*Derivative(Denominator(f), i)) / Denominator(f)^2 >;
found := false;
for T in Subsets(Set(vary), fd - #sv) do
  Ts := Sort(Setseq(T)); X := sv cat [ INV[k] : k in Ts ];
  if #X gt 0 then
    J := Matrix(K, #X, nv, [ spec(Dq(x, i), PTS[1]) : i in [1..nv], x in X ]);
    if Rank(J) lt #X then continue; end if;
  end if;
  Xs := [ [ spec(x, pt) : x in X ] : pt in PTS ];
  fits := []; good := true;
  for k in [ k : k in vary | k notin Ts ] do
    ok := false;
    if #X eq 0 then good := false; break; end if;
    for d in [1..4] do
      R, Pp := FitRat(Xs, [ spec(INV[k], pt) : pt in PTS ], d);
      for r in R do
        if r[2] eq 0 then continue; end if;
        // exact check in F
        if Evaluate(r[1], X) eq INV[k] * Evaluate(r[2], X) then Append(~fits, <k, r>); ok := true; break; end if;
      end for;
      if ok then break; end if;
    end for;
    if not ok then good := false; break; end if;
  end for;
  if not good then continue; end if;
  found := true;
  printf "TNF %s EXACT: coordinates %%o + invariants %%o; Jacobian rank %%o = family dim %%o\\n", %s, [ <S[k][1], mon(S[k][2])> : k in Ts ], #X, fd;
  for i in [1..6] do
    printf "ROW %%o", mon(piv[i]);
    for k in [ k : k in [1..#S] | S[k][1] eq i ] do
      if k notin vary then printf " | %%o : %%o", mon(S[k][2]), INV[k];
      elif k in Ts then printf " | %%o : C%%o", mon(S[k][2]), Index(Ts, k) + #sv;
      else r := [ f[2] : f in fits | f[1] eq k ][1]; printf " | %%o : (%%o)/(%%o)", mon(S[k][2]), r[1], r[2];
      end if;
    end for;
    printf "\\n";
  end for;
  break;
end for;
if not found then printf "TNF %s NO FORM\\n"; end if;
quit;
''' % (lab, ', '.join(snames), fd, lab, str(snames).replace("'", '"'), lab)
import os; os.makedirs('tnf', exist_ok=True)
open('tnf/%s.m' % lab, 'w').write(mag)
print(lab, 'fd', fd, 's', snames, 'params', free)
