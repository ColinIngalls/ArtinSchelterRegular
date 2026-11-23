D := 4; NR := 16; NRel := 6;
// stratum 80: rank 3, T = [[0, 0, 1, 3], [0, 2, 1, 1], [1, 1, 1, 1], [2, 0, 1, 1]], contains ref R1
StratumId := 80; N := 2; E := [1, 1, 0, 0]; P := [[1, 1, -3, 1]];
NC := 13;
Entries := [<12,16,1,[0, 0, 0, 0]>,<16,12,1,[0, 0, 0, 1]>,<16,15,1,[0, 0, 0, 2]>,<15,16,1,[0, 0, 0, 3]>,<8,7,2,[0, 0, 0, 0]>,<15,6,2,[0, 0, 0, 1]>,<10,14,2,[0, 0, 1, 1]>,<6,12,2,[0, 1, 1, 1]>,<7,8,3,[0, 0, 0, 0]>,<12,6,3,[0, 0, 1, 0]>,<14,10,3,[0, 0, 1, 1]>,<6,15,3,[0, 1, 1, 1]>,<8,10,4,[0, 0, 0, 0]>,<14,7,4,[0, 0, 0, 1]>,<7,14,4,[0, 1, 0, 1]>,<10,8,4,[0, 1, 1, 1]>,<4,7,5,[0, 0, 0, 0]>,<15,2,5,[0, 0, 0, 1]>,<10,13,5,[0, 0, 1, 1]>,<5,12,5,[0, 1, 1, 1]>,<3,8,6,[0, 0, 0, 0]>,<12,2,6,[0, 0, 1, 0]>,<14,9,6,[0, 0, 1, 1]>,<5,15,6,[0, 1, 1, 1]>,<4,10,7,[0, 0, 0, 0]>,<14,3,7,[0, 0, 0, 1]>,<7,13,7,[0, 1, 0, 1]>,<9,8,7,[0, 1, 1, 1]>,<2,12,8,[0, 0, 0, 0]>,<8,3,8,[0, 1, 0, 0]>,<15,5,8,[0, 1, 0, 1]>,<9,14,8,[0, 1, 1, 1]>,<3,14,9,[0, 0, 0, 0]>,<10,4,9,[0, 0, 1, 0]>,<8,9,9,[0, 1, 1, 0]>,<13,7,9,[0, 1, 1, 1]>,<2,15,10,[0, 0, 0, 0]>,<7,4,10,[0, 1, 0, 0]>,<12,5,10,[0, 1, 1, 0]>,<13,10,10,[0, 1, 1, 1]>,<4,3,11,[0, 0, 0, 0]>,<15,1,11,[0, 0, 0, 1]>,<9,13,11,[0, 0, 1, 1]>,<1,12,11,[1, 0, 1, 1]>,<3,4,12,[0, 0, 0, 0]>,<12,1,12,[0, 0, 1, 0]>,<13,9,12,[0, 0, 1, 1]>,<1,15,12,[1, 0, 1, 1]>,<4,9,13,[0, 0, 0, 0]>,<13,3,13,[0, 0, 0, 1]>,<3,13,13,[1, 0, 0, 1]>,<9,4,13,[1, 0, 1, 1]>];
Blocks := [<[3, 7, 9, 10],[4, 8, 13, 14]>,<[4, 8, 13, 14],[3, 7, 9, 10]>,<[1, 2, 5, 6, 16],[12, 15]>,<[12, 15],[1, 2, 5, 6, 16]>];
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
// ---- m2B step 1: the generators of the combo ideal as polynomials in (s, c) over K,
// denominators cleared, for Macaulay2 (v_1..v_m = s, v_{m+1}.. = c, zz = zeta_N if N > 2).
// Without the two-generator-lemma minors (added per prime at import). One block per proven dual pair (equal minor ideals, B = D1 A^T D2).
r := OnlyCombo;
gens := [];
dualSecond := { pr[2] : pr in DualPairs };
for i in [1..#Bs] do
    if r[i] + 1 le Min(Nrows(Bs[i]), Ncols(Bs[i])) and i notin dualSecond then gens cat:= Minors(Bs[i], r[i] + 1); end if;
    if r[i] eq 0 then gens cat:= [ c[k] : k in [1..NC] | exists{e : e in Eltseq(Bs[i]) | Degree(e, c[k]) gt 0} ]; end if;
end for;
PR<[v]> := PolynomialRing(K, m + NC);
toPR := function(g)
    cs, ms := CoefficientsAndMonomials(g);
    if m eq 0 then
        return &+[ PR | PR!cs[i] * &*[ PR | v[k]^Degree(ms[i], c[k]) : k in [1..NC] ] : i in [1..#cs] ];
    end if;
    d := LCM([ Denominator(x) : x in cs ]);
    return &+[ PR | Evaluate(Numerator(cs[i] * d), [ v[j] : j in [1..m] ]) * &*[ PR | v[m+k]^Degree(ms[i], c[k]) : k in [1..NC] ] : i in [1..#cs] ];
end function;
printf "M2VARS %o %o %o\n", m, NC, N;
if N gt 2 then printf "M2CYC %o\n", Evaluate(CyclotomicPolynomial(N), PolynomialRing(Rationals()).1); end if;
for g in gens do if g ne 0 then printf "M2GEN %o\n", toPR(g); end if; end for;
quit;
