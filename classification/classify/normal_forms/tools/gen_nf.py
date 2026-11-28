# python3 gen_nf.py FAM a ncoords [usq] -> FAM_nf.m (Magma): eigenbasis of N_a, torus normalisation, invariants, fits
import re, sys
lab, a, nc = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
usq = 'usq' in sys.argv[4:]
nos = 'nos' in sys.argv[4:]
nolam = 'nolam' in sys.argv[4:]
txt = open(lab + '.m2').read(); hdr = txt.split('\n')[0]
N = int(re.search(r'N=(\d+)', hdr).group(1))
e = [int(v) for v in re.search(r'e=\(([^)]*)\)', hdr).group(1).split(',')]
P = re.search(r'P=(\[\[.*\]\])', hdr); P = eval(P.group(1)) if P else []
w = [tuple([e[i] % N] + [row[i] for row in P]) for i in range(4)]
pair = [i + 1 for i in range(4) if sum(1 for j in range(4) if w[j] == w[i]) == 2]
params = eval(re.search(r'famParams = (\{.*\});', txt).group(1).replace('{', '[').replace('}', ']'))
sidx = [i + 1 for i, p in enumerate(params) if p in ('s1', 'u1', 's2')]
CP = {1: 'z-1', 2: 'z+1', 3: 'z^2+z+1', 4: 'z^2+1', 5: 'z^4+z^3+z^2+z+1', 6: 'z^2-z+1', 8: 'z^4+1', 10: 'z^4-z^3+z^2-z+1', 12: 'z^4-z^2+1'}
m = re.search(r'-- # (z\^.*) = 0', txt); zpoly = m.group(1) if m else CP[N]
rr = re.search(r'-- # r\^2 \+ (\S+) = 0', txt)
field = f'Qx<t> := PolynomialRing(Rationals()); fz := Factorization(Evaluate(Polynomial([0,1]), t)*0 + ({zpoly.replace("z","t")}))[1][1];\n'
field += 'if Degree(fz) gt 1 then K1<z> := NumberField(fz); else K1 := Rationals(); z := K1!Roots(fz)[1][1]; end if;\n'
if rr:
    field += f'pr := Polynomial(K1, [{rr.group(1)}, 0, 1]); if IsIrreducible(pr) then K<r> := ext<K1 | pr>; z := K!z; else K := K1; r := Roots(pr)[1][1]; end if;\n'
else:
    field += 'K := K1;\n'
mag = field + f'''
idx := func< i, j | 4*(i-1) + j >;
pair := {pair};
load "nf_lib.m"; load "fit_lib.m";
load "pts/{lab}_pts.m";
sidx := {sidx};
// canonical order of the two eigenvalues: write each as sign * z^j * s^k (s = first eta parameter), + first
function OrderEvs(evs, pv)
  sv := (#sidx gt 0) select pv[sidx[1]] else K!1;
  if #sidx gt 0 and {str('u1' in params).lower()} then sv := pv[sidx[1]]^2; end if;
  if #sidx gt 0 and {str(usq).lower()} then okq, sv := IsSquare(sv); end if;
  key := func< x | exists(kk){{ [j,k] : j in [0..2*{N}-1], k in [-8..8] | x eq z^j*sv^k }} select kk else [99,99] >;
  k1 := key(evs[1]); k2 := key(evs[2]);
  if k1 eq [99,99] and k2 eq [99,99] then return evs, false; end if;
  if k2 lt k1 then return [evs[2], evs[1]], true; end if;
  return evs, true;
end function;
NF := [* *]; PVs := [* *]; LAM := [* *]; nbad := 0; RT := [* *]; MS := [* *];
for p in [1..#PTS] do
  M0 := EchelonForm(PTS[p]);
  ok, Nm := NmatOf(M0, {a}, pair);
  if not ok then nbad +:= 1; continue; end if;
  rts := [ x[1] : x in Roots(CharacteristicPolynomial(Nm)) ];
  if #rts lt 2 then nbad +:= 1; continue; end if;
  Append(~RT, rts); Append(~MS, <M0, Nm, PV[p]>);
end for;
constEv := #RT gt 0 and forall{{ q : q in [1..#RT] | Seqset(RT[q]) eq Seqset(RT[1]) }};
useLam := false;
for q in [1..#MS] do
  evs, okk := OrderEvs(RT[q], MS[q][3]);
  if not okk then
    if constEv then evs := RT[1]; else evs := RT[q]; useLam := true; end if;
  end if;
  Append(~NF, EigenTransform(MS[q][1], pair, MS[q][2], evs)); Append(~PVs, MS[q][3]); Append(~LAM, evs[1]);
end for;
printf "constant eigenvalues %o, eigenvalue used as coordinate %o\\n", constEv, useLam;
printf "points used %o, skipped %o\\n", #NF, nbad;
S := Support(NF[1]);
printf "support sizes: %o\\n", {{ #Support(m) : m in NF }};
Sn := ChooseNormalisers(NF[1], S);
printf "normalisers %o\\n", Sn;
INV := [ TorusInvariants(m, S, Sn) : m in NF ];
mon := func< c | Sprintf("x%ox%o", (c-1) div 4 + 1, (c-1) mod 4 + 1) >;
piv := [ Min([ c : c in [1..16] | NF[1][i,c] ne 0 ]) : i in [1..6] ];
vary := [ k : k in [1..#S] | #{{ INV[p][k] : p in [1..#INV] }} gt 1 ];
for k in [1..#S] do
  printf "  row %o (%o): %o coeff %o\\n", S[k][1], mon(piv[S[k][1]]), mon(S[k][2]), k in vary select "VARIES" else Sprint(INV[1][k]);
end for;
// coordinates: the s-parameters plus subsets of the varying invariants
spv := [ [ PVs[p][i] : i in sidx ] : p in [1..#PVs] ];
if {str(usq).lower()} then spv := [ [ Sqrt(x) : x in v ] : v in spv ]; end if;
if useLam and not {str(nolam).lower()} then spv := [ ({str(nos).lower()} select [] else spv[p]) cat [ LAM[p] ] : p in [1..#spv] ]; end if;
nsp := #spv[1];
best := 0;
for T in Subsets(Set(vary), Max(0, {nc} - nsp)) do
  Ts := Sort(Setseq(T));
  Xs := [ spv[p] cat [ INV[p][k] : k in Ts ] : p in [1..#INV] ];
  out := []; good := true;
  for k in [ k : k in vary | k notin Ts ] do
    found := false;
    for d in [1..4] do
      R, Pp := FitRat(Xs, [ INV[p][k] : p in [1..#INV] ], d);
      R := [ x : x in R | x[2] ne 0 and forall{{ q : q in [1..#Xs] | Evaluate(x[2], Xs[q]) ne 0 }} ];
      if #R gt 0 then Append(~out, <k, d, R[1]>); found := true; break; end if;
    end for;
    if not found then good := false; break; end if;
  end for;
  if good then
    printf "FIT coords (s-params %o, lambda %o) + %o:\\n", sidx, useLam, [ <S[k][1], mon(S[k][2])> : k in Ts ];
    for o in out do printf "   row %o %o = (%o)/(%o)\\n", S[o[1]][1], mon(S[o[1]][2]), o[3][1], o[3][2]; end for;
    best +:= 1; if best ge 3 then break; end if;
  end if;
end for;
if best eq 0 then printf "NO FIT with %o coordinates\\n", {nc}; end if;
quit;
'''
open(lab + '_nf.m', 'w').write(mag)
