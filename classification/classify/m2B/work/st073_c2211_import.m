D := 4; NR := 16; NRel := 6;
// stratum 73: rank 3, T = [[0, 0, 0, 1], [0, 1, 2, 1], [1, 1, 1, 1], [2, 1, 0, 1]], contains ref R1
StratumId := 73; N := 1; E := [0, 0, 0, 0]; P := [[1, -2, 1, 0]];
NC := 12;
Entries := [<8,11,1,[0, 0, 0, 0]>,<15,7,1,[0, 0, 0, 1]>,<11,14,1,[0, 0, 1, 1]>,<10,12,1,[0, 0, 2, 1]>,<7,12,2,[0, 0, 0, 0]>,<12,7,2,[0, 0, 1, 0]>,<15,10,2,[0, 0, 1, 1]>,<10,15,2,[0, 0, 2, 1]>,<7,15,3,[0, 0, 0, 0]>,<11,8,3,[0, 0, 1, 0]>,<12,10,3,[0, 0, 2, 0]>,<14,11,3,[0, 0, 2, 1]>,<4,7,4,[0, 0, 0, 0]>,<15,2,4,[0, 0, 0, 1]>,<10,13,4,[0, 0, 1, 1]>,<5,12,4,[0, 1, 1, 1]>,<3,8,5,[0, 0, 0, 0]>,<12,2,5,[0, 0, 1, 0]>,<14,9,5,[0, 0, 1, 1]>,<5,15,5,[0, 1, 1, 1]>,<4,10,6,[0, 0, 0, 0]>,<14,3,6,[0, 0, 0, 1]>,<7,13,6,[0, 1, 0, 1]>,<9,8,6,[0, 1, 1, 1]>,<2,12,7,[0, 0, 0, 0]>,<8,3,7,[0, 1, 0, 0]>,<15,5,7,[0, 1, 0, 1]>,<9,14,7,[0, 1, 1, 1]>,<3,14,8,[0, 0, 0, 0]>,<10,4,8,[0, 0, 1, 0]>,<8,9,8,[0, 1, 1, 0]>,<13,7,8,[0, 1, 1, 1]>,<2,15,9,[0, 0, 0, 0]>,<7,4,9,[0, 1, 0, 0]>,<12,5,9,[0, 1, 1, 0]>,<13,10,9,[0, 1, 1, 1]>,<4,2,10,[0, 0, 0, 0]>,<14,1,10,[0, 0, 0, 1]>,<5,13,10,[0, 1, 0, 1]>,<1,8,10,[1, 1, 0, 1]>,<2,4,11,[0, 0, 0, 0]>,<8,1,11,[0, 1, 0, 0]>,<13,5,11,[0, 1, 0, 1]>,<1,14,11,[1, 1, 0, 1]>,<4,5,12,[0, 0, 0, 0]>,<13,2,12,[0, 0, 0, 1]>,<2,13,12,[1, 0, 0, 1]>,<5,4,12,[1, 1, 0, 1]>];
Blocks := [<[2, 5, 7, 10],[4, 12, 13, 15]>,<[4, 12, 13, 15],[2, 5, 7, 10]>,<[1, 3, 9, 11],[8, 14]>,<[8, 14],[1, 3, 9, 11]>];
DualPairs := [<1,2>,<3,4>];
OnlyCombo := [2, 2, 1, 1];
// Stage B: fibre of KAS -> G_m^4 over the generic point of one stratum.
// Data header (prepended) defines: D (dimension = #generators), NR (#rows =
// D^(D-2)), NRel (#relations = D choose 2), StratumId, N, E, P (list of free exponent
// vectors), NC, Entries (<row, col, k, eta-exponent>), Blocks (<rows, cols>),
// DualPairs (proven equal-rank block pairs), OnlyCombo ([] = all combos).
// For each block-rank combination (sum NRel, r_i <= generic rank, r_i <= #cols-1,
// dual blocks equal) it decomposes
//   I = <c_k of rank-0 blocks> + (r_i+1)-minors of each block + 2x2 minors of
//       the relations confined to two generators (two-generator lemma)
// and prints every prime component on which each block has rank exactly r_i.
// Output is printed combination by combination, so a timeout keeps what finished.
SetColumns(0);
// ---- (m2B: stage-B setup copied from stageB_template.m)
t0 := Realtime();
K<z> := CyclotomicField(N);
m := #P;
if m gt 0 then
    F := RationalFunctionField(K, m);
    AssignNames(~F, [ Sprintf("s%o", j) : j in [1..m] ]);
    eta := [ F!(z^E[i]) * &*[ F | F.j^P[j][i] : j in [1..m] ] : i in [1..D] ];
else
    F := K;
    eta := [ z^E[i] : i in [1..D] ];
end if;
R<[c]> := PolynomialRing(F, NC);
M := ZeroMatrix(R, NR, D^2);
for t in Entries do M[t[1], t[2]] +:= c[t[3]] * &*[ eta[i]^t[4][i] : i in [1..D] ]; end for;
Bs := [* Submatrix(M, b[1], b[2]) : b in Blocks *];
if #OnlyCombo gt 0 then
    // per-combo rerun: the combo was computed from an earlier run's caps (or a term-rank bound)
    combos := [ OnlyCombo ];
    printf "STRATUM %o NC=%o blocks=%o ONLY combo=%o combos=1\n", StratumId, NC,
        [ Sprintf("%ox%o", #b[1], #b[2]) : b in Blocks ], OnlyCombo;
else
    FF := FieldOfFractions(R);
    gr := [ Rank(ChangeRing(B, FF)) : B in Bs ];
    caps := [ Min(gr[i], #Blocks[i][2] - 1) : i in [1..#Blocks] ];
    for pr in DualPairs do
        caps[pr[1]] := Min(caps[pr[1]], caps[pr[2]]); caps[pr[2]] := caps[pr[1]];
    end for;
    combos := [ [ r[i] : i in [1..#caps] ] : r in CartesianProduct([ [0..cp] : cp in caps ]) |
                &+[ r[i] : i in [1..#caps] ] eq NRel and forall{pr : pr in DualPairs | r[pr[1]] eq r[pr[2]]} ];
    printf "STRATUM %o NC=%o blocks=%o granks=%o caps=%o combos=%o\n", StratumId, NC,
        [ Sprintf("%ox%o", #b[1], #b[2]) : b in Blocks ], gr, caps, #combos;
end if;
mid := func< a, b | D*(a-1) + b >;
two := [];
for a in [1..D], b in [a+1..D] do
    W := [ mid(x,y) : x in [a,b], y in [a,b] ];
    conf := [ i : i in [1..NR] | not IsZero(M[i]) and forall{j : j in [1..D^2] | j in W or IsZero(M[i,j])} ];
    if #conf ge 2 then two cat:= Minors(Submatrix(M, conf, W), 2); end if;
end for;
// ---- m2B step 3: import Macaulay2's minimal primes over Q[zz, s, c] (dominant over the
// s-torus), split each over F = K(s) (Galois conjugates) and filter exactly like stage B.
PR<[v]> := PolynomialRing(K, m + NC);
toR := hom< PR -> R | [ R!F.j : j in [1..m] ] cat [ c[k] : k in [1..NC] ] >;
M2Primes := [ [ PR | v[12], v[9], v[8], v[2], v[1]^2*v[3]*v[13]-v[5]*v[10], v[1]*v[4]*v[5]^2-v[1]*v[3]*v[5]*v[6]+v[1]*v[3]^2*v[11]-v[3]*v[5]*v[7], v[1]*v[3]^2*v[7]*v[13]-v[4]*v[5]^2*v[10]+v[3]*v[5]*v[6]*v[10]-v[3]^2*v[10]*v[11], v[1]^2*v[4]*v[5]*v[13]-v[1]*v[3]*v[7]*v[13]-v[5]*v[6]*v[10]+v[3]*v[10]*v[11], v[1]^4*v[4]*v[13]^2-v[1]^2*v[6]*v[10]*v[13]-v[1]*v[7]*v[10]*v[13]+v[10]^2*v[11], v[4]^2*v[5]^4*v[10]-2*v[3]*v[4]*v[5]^3*v[6]*v[10]+v[3]^2*v[5]^2*v[6]^2*v[10]+2*v[3]^2*v[4]*v[5]^2*v[10]*v[11]-2*v[3]^3*v[5]*v[6]*v[10]*v[11]+v[3]^4*v[10]*v[11]^2-v[3]^3*v[5]*v[7]^2*v[13] ], [ PR | v[11], v[7], v[6], v[4], v[1]*v[3]*v[9]*v[13]-v[3]*v[5]*v[12]+v[3]*v[8]*v[13]-v[2]*v[10]*v[13], v[1]^2*v[3]*v[13]-v[5]*v[10], v[1]*v[3]*v[5]*v[12]-v[1]*v[3]*v[8]*v[13]+v[1]*v[2]*v[10]*v[13]-v[5]*v[9]*v[10], v[1]^2*v[2]*v[13]^2-v[1]*v[5]*v[9]*v[13]+v[5]^2*v[12]-v[5]*v[8]*v[13], v[1]^2*v[3]^2*v[12]-v[1]*v[3]*v[9]*v[10]-v[3]*v[8]*v[10]+v[2]*v[10]^2, v[3]^2*v[5]^2*v[12]^2-v[3]*v[5]*v[9]^2*v[10]*v[13]-2*v[3]^2*v[5]*v[8]*v[12]*v[13]+2*v[2]*v[3]*v[5]*v[10]*v[12]*v[13]+v[3]^2*v[8]^2*v[13]^2-2*v[2]*v[3]*v[8]*v[10]*v[13]^2+v[2]^2*v[10]^2*v[13]^2 ], [ PR | v[9]*v[11]-v[6]*v[12], v[8]*v[11]-v[7]*v[12], v[2]*v[11]-v[4]*v[12], v[6]*v[8]-v[7]*v[9], v[2]*v[7]-v[4]*v[8], v[2]*v[6]-v[4]*v[9], v[1]*v[4]*v[13]-v[3]*v[11], v[1]*v[2]*v[13]-v[3]*v[12], v[1]*v[4]*v[5]-v[1]*v[3]*v[6]-v[3]*v[7]+v[4]*v[10], v[1]*v[2]*v[5]-v[1]*v[3]*v[9]-v[3]*v[8]+v[2]*v[10], v[1]^2*v[9]*v[13]-v[1]*v[5]*v[12]+v[1]*v[8]*v[13]-v[10]*v[12], v[1]^2*v[6]*v[13]-v[1]*v[5]*v[11]+v[1]*v[7]*v[13]-v[10]*v[11], v[1]^2*v[3]*v[13]-v[1]*v[4]*v[12]+v[7]*v[9]-v[5]*v[10], v[3]*v[4]*v[5]*v[12]-v[3]^2*v[6]*v[12]-v[3]*v[4]*v[8]*v[13]+v[2]*v[4]*v[10]*v[13], v[2]*v[3]*v[5]*v[12]-v[3]^2*v[9]*v[12]-v[2]*v[3]*v[8]*v[13]+v[2]^2*v[10]*v[13], v[1]*v[3]*v[5]*v[12]-v[1]*v[4]*v[9]*v[12]-v[1]*v[3]*v[8]*v[13]+v[7]*v[9]^2-v[5]*v[9]*v[10]+v[3]*v[10]*v[12], v[1]*v[3]^2*v[12]-v[1]*v[2]*v[4]*v[12]+v[4]*v[8]*v[9]-v[2]*v[5]*v[10], v[3]*v[4]*v[5]*v[11]-v[3]^2*v[6]*v[11]-v[3]*v[4]*v[7]*v[13]+v[4]^2*v[10]*v[13], v[1]*v[3]*v[5]*v[11]-v[1]*v[4]*v[6]*v[12]-v[1]*v[3]*v[7]*v[13]+v[6]*v[7]*v[9]-v[5]*v[6]*v[10]+v[3]*v[10]*v[11], v[1]*v[3]^2*v[11]-v[1]*v[4]^2*v[12]+v[4]*v[7]*v[9]-v[4]*v[5]*v[10], v[1]*v[7]*v[9]^2*v[13]-v[1]*v[5]*v[9]*v[10]*v[13]+v[1]*v[3]*v[10]*v[12]*v[13]-v[5]*v[7]*v[9]*v[12]+v[5]^2*v[10]*v[12]-v[4]*v[10]*v[12]^2+v[7]*v[8]*v[9]*v[13]-v[5]*v[8]*v[10]*v[13], v[1]*v[6]*v[7]*v[9]*v[13]-v[1]*v[5]*v[6]*v[10]*v[13]+v[1]*v[3]*v[10]*v[11]*v[13]+v[5]^2*v[10]*v[11]-v[5]*v[6]*v[7]*v[12]-v[4]*v[10]*v[11]*v[12]+v[7]^2*v[9]*v[13]-v[5]*v[7]*v[10]*v[13], v[3]*v[5]^2*v[12]^2-v[3]*v[6]*v[9]*v[12]^2+v[7]*v[9]^3*v[13]-v[5]*v[9]^2*v[10]*v[13]-2*v[3]*v[5]*v[8]*v[12]*v[13]+v[2]*v[5]*v[10]*v[12]*v[13]+v[3]*v[9]*v[10]*v[12]*v[13]+v[3]*v[8]^2*v[13]^2-v[2]*v[8]*v[10]*v[13]^2, v[3]^2*v[5]*v[12]^2-v[3]*v[4]*v[9]*v[12]^2+v[4]*v[8]*v[9]^2*v[13]-v[2]*v[5]*v[9]*v[10]*v[13]-v[3]^2*v[8]*v[12]*v[13]+v[2]*v[3]*v[10]*v[12]*v[13], v[3]^3*v[12]^2-v[2]*v[3]*v[4]*v[12]^2+v[2]*v[4]*v[8]*v[9]*v[13]-v[2]^2*v[5]*v[10]*v[13], v[3]*v[5]^2*v[11]*v[12]-v[3]*v[6]^2*v[12]^2+v[6]*v[7]*v[9]^2*v[13]-v[5]*v[6]*v[9]*v[10]*v[13]-2*v[3]*v[5]*v[7]*v[12]*v[13]+v[4]*v[5]*v[10]*v[12]*v[13]+v[3]*v[6]*v[10]*v[12]*v[13]+v[3]*v[7]*v[8]*v[13]^2-v[4]*v[8]*v[10]*v[13]^2, v[3]^2*v[5]*v[11]*v[12]-v[3]*v[4]*v[6]*v[12]^2+v[4]*v[7]*v[9]^2*v[13]-v[4]*v[5]*v[9]*v[10]*v[13]-v[3]^2*v[7]*v[12]*v[13]+v[3]*v[4]*v[10]*v[12]*v[13], v[3]^3*v[11]*v[12]-v[3]*v[4]^2*v[12]^2+v[4]^2*v[8]*v[9]*v[13]-v[2]*v[4]*v[5]*v[10]*v[13], v[4]*v[5]*v[8]*v[9]*v[12]-v[3]*v[7]*v[9]^2*v[12]-v[2]*v[5]^2*v[10]*v[12]+v[3]*v[5]*v[9]*v[10]*v[12]-v[3]^2*v[10]*v[12]^2+v[2]*v[4]*v[10]*v[12]^2-v[4]*v[8]^2*v[9]*v[13]+v[2]*v[5]*v[8]*v[10]*v[13], v[4]*v[5]*v[7]*v[9]*v[12]-v[3]*v[6]*v[7]*v[9]*v[12]-v[4]*v[5]^2*v[10]*v[12]+v[3]*v[5]*v[6]*v[10]*v[12]-v[3]^2*v[10]*v[11]*v[12]+v[4]^2*v[10]*v[12]^2-v[4]*v[7]*v[8]*v[9]*v[13]+v[4]*v[5]*v[8]*v[10]*v[13], v[3]*v[5]^2*v[11]^2-v[3]*v[6]^2*v[11]*v[12]+v[6]^2*v[7]*v[9]*v[13]-v[5]*v[6]^2*v[10]*v[13]-2*v[3]*v[5]*v[7]*v[11]*v[13]+v[4]*v[5]*v[10]*v[11]*v[13]+v[3]*v[6]*v[10]*v[11]*v[13]+v[3]*v[7]^2*v[13]^2-v[4]*v[7]*v[10]*v[13]^2, v[3]^2*v[5]*v[11]^2-v[3]*v[4]*v[6]*v[11]*v[12]+v[4]*v[6]*v[7]*v[9]*v[13]-v[4]*v[5]*v[6]*v[10]*v[13]-v[3]^2*v[7]*v[11]*v[13]+v[3]*v[4]*v[10]*v[11]*v[13], v[3]^3*v[11]^2-v[3]*v[4]^2*v[11]*v[12]+v[4]^2*v[7]*v[9]*v[13]-v[4]^2*v[5]*v[10]*v[13], v[4]*v[5]^2*v[10]*v[11]-v[3]*v[5]*v[6]*v[10]*v[11]+v[3]^2*v[10]*v[11]^2-v[4]*v[5]*v[6]*v[7]*v[12]+v[3]*v[6]^2*v[7]*v[12]-v[4]^2*v[10]*v[11]*v[12]+v[4]*v[7]^2*v[9]*v[13]-v[4]*v[5]*v[7]*v[10]*v[13], v[4]*v[5]*v[8]*v[9]^2-v[3]*v[7]*v[9]^3-v[2]*v[5]^2*v[9]*v[10]+v[3]*v[5]*v[9]^2*v[10]+v[3]^2*v[5]*v[8]*v[12]-v[3]*v[4]*v[8]*v[9]*v[12]-v[3]^2*v[9]*v[10]*v[12]+v[2]*v[4]*v[9]*v[10]*v[12]-v[3]^2*v[8]^2*v[13]+v[2]*v[3]*v[8]*v[10]*v[13], v[4]*v[5]*v[7]*v[9]^2-v[3]*v[6]*v[7]*v[9]^2-v[4]*v[5]^2*v[9]*v[10]+v[3]*v[5]*v[6]*v[9]*v[10]+v[3]^2*v[5]*v[7]*v[12]-v[3]*v[4]*v[7]*v[9]*v[12]-v[3]^2*v[6]*v[10]*v[12]+v[4]^2*v[9]*v[10]*v[12]-v[3]^2*v[7]*v[8]*v[13]+v[3]*v[4]*v[8]*v[10]*v[13], v[4]^2*v[5]*v[8]*v[9]-v[3]*v[4]*v[7]*v[9]^2-v[2]*v[4]*v[5]^2*v[10]+v[3]*v[4]*v[5]*v[9]*v[10]+v[3]^3*v[7]*v[12]-v[3]*v[4]^2*v[8]*v[12]-v[3]^2*v[4]*v[10]*v[12]+v[2]*v[4]^2*v[10]*v[12], v[2]*v[4]*v[5]*v[8]*v[9]-v[3]*v[4]*v[8]*v[9]^2-v[2]^2*v[5]^2*v[10]+v[2]*v[3]*v[5]*v[9]*v[10]+v[3]^3*v[8]*v[12]-v[2]*v[3]*v[4]*v[8]*v[12]-v[2]*v[3]^2*v[10]*v[12]+v[2]^2*v[4]*v[10]*v[12], v[4]*v[5]*v[6]*v[7]*v[9]-v[3]*v[6]^2*v[7]*v[9]-v[4]*v[5]^2*v[6]*v[10]+v[3]*v[5]*v[6]^2*v[10]+v[3]^2*v[5]*v[7]*v[11]-v[3]^2*v[6]*v[10]*v[11]-v[3]*v[4]*v[6]*v[7]*v[12]+v[4]^2*v[6]*v[10]*v[12]-v[3]^2*v[7]^2*v[13]+v[3]*v[4]*v[7]*v[10]*v[13], v[4]^2*v[5]*v[7]*v[9]-v[3]*v[4]*v[6]*v[7]*v[9]-v[4]^2*v[5]^2*v[10]+v[3]*v[4]*v[5]*v[6]*v[10]+v[3]^3*v[7]*v[11]-v[3]^2*v[4]*v[10]*v[11]-v[3]*v[4]^2*v[7]*v[12]+v[4]^3*v[10]*v[12] ], [ PR | v[9]*v[11]-v[6]*v[12], v[8]*v[11]-v[7]*v[12], v[2]*v[11]-v[4]*v[12], v[1]*v[9]-v[8], v[6]*v[8]-v[7]*v[9], v[5]*v[8]-v[9]*v[10], v[5]*v[7]-v[6]*v[10], v[2]*v[7]-v[4]*v[8], v[2]*v[6]-v[4]*v[9], v[1]*v[6]-v[7], v[1]*v[5]-v[10], v[1]*v[4]*v[13]-2*v[5]*v[6]+v[3]*v[11], v[1]*v[3]*v[13]-v[5]^2-v[6]*v[9]+v[4]*v[12], v[1]*v[2]*v[13]-2*v[5]*v[9]+v[3]*v[12], 2*v[6]*v[9]^2+v[3]*v[5]*v[12]-2*v[4]*v[9]*v[12]-2*v[3]*v[8]*v[13]+v[2]*v[10]*v[13], 2*v[5]*v[9]^2-v[3]*v[9]*v[12]-v[2]*v[8]*v[13], 2*v[6]^2*v[9]+v[3]*v[5]*v[11]-2*v[4]*v[6]*v[12]-2*v[3]*v[7]*v[13]+v[4]*v[10]*v[13], 2*v[5]*v[6]*v[9]-v[3]*v[6]*v[12]-v[4]*v[8]*v[13], 2*v[5]^2*v[9]-v[3]*v[5]*v[12]-v[2]*v[10]*v[13], 2*v[5]*v[6]^2-v[3]*v[6]*v[11]-v[4]*v[7]*v[13], 2*v[5]^2*v[6]-v[3]*v[5]*v[11]-v[4]*v[10]*v[13], 2*v[5]^3-2*v[4]*v[5]*v[12]+v[3]*v[6]*v[12]+v[4]*v[8]*v[13]-2*v[3]*v[10]*v[13], v[4]*v[5]^2-2*v[3]*v[5]*v[6]+v[4]*v[6]*v[9]+v[3]^2*v[11]-v[4]^2*v[12], v[2]*v[5]^2-2*v[3]*v[5]*v[9]+v[4]*v[9]^2+v[3]^2*v[12]-v[2]*v[4]*v[12] ] ];

r := OnlyCombo;
t1 := Realtime();
comps := [];
for pg in M2Primes do
    I := ideal< R | [ toR(g) : g in pg ] >;
    comps cat:= RadicalDecomposition(I);
end for;
nkeep := 0;
for ci in [1..#comps] do
    Q := comps[ci];
    if Dimension(Q) le 0 then continue; end if;
    low := exists{i : i in [1..#Bs] | r[i] gt 0 and
                  forall{mm : mm in Minors(Bs[i], r[i]) | NormalForm(mm, Q) eq 0}};
    if low then continue; end if;
    zero := [ k : k in [1..NC] | NormalForm(c[k], Q) eq 0 ];
    nkeep +:= 1;
    printf "COMP %o %o %o dim=%o zero=%o\n", StratumId, r, ci, Dimension(Q), zero;
    for g in GroebnerBasis(Q) do printf "GEN %o %o %o %o\n", StratumId, r, ci, g; end for;
end for;
printf "COMBO %o %o components=%o kept=%o (%.1os, via Macaulay2 minimalPrimes)\n", StratumId, r, #comps, nkeep, Realtime(t1);
printf "STRATUM %o DONE (%.1os)\n", StratumId, Realtime(t0);
quit;

