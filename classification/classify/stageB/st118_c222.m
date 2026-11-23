// stratum 118: rank 4, T = [[0, 0, 1, 1], [0, 0, 2, 2], [0, 1, 0, 1], [0, 1, 1, 2], [0, 2, 0, 2], [1, 0, 0, 3], [1, 0, 3, 0], [1, 1, 2, 0], [1, 2, 1, 0], [1, 3, 0, 0], [2, 0, 1, 1], [2, 1, 0, 1]], contains ref R3a
StratumId := 118; N := 6; E := [3, 5, 5, 1]; P := [];
NC := 22;
Entries := [<12,15,1,[0, 0, 0, 0]>,<15,12,1,[0, 0, 0, 1]>,<12,12,2,[0, 0, 0, 0]>,<16,11,2,[0, 0, 0, 1]>,<15,15,2,[0, 0, 0, 2]>,<11,16,2,[0, 0, 1, 2]>,<8,14,3,[0, 0, 0, 0]>,<14,8,3,[0, 0, 0, 1]>,<8,12,4,[0, 0, 0, 0]>,<16,7,4,[0, 0, 0, 1]>,<15,14,4,[0, 0, 0, 2]>,<10,16,4,[0, 0, 1, 2]>,<8,15,5,[0, 0, 0, 0]>,<15,8,5,[0, 0, 0, 1]>,<12,14,5,[0, 0, 1, 1]>,<14,12,5,[0, 0, 1, 2]>,<7,16,6,[0, 0, 0, 0]>,<12,8,6,[0, 0, 1, 0]>,<16,10,6,[0, 0, 1, 1]>,<14,15,6,[0, 0, 1, 2]>,<8,8,7,[0, 0, 0, 0]>,<16,6,7,[0, 0, 0, 1]>,<14,14,7,[0, 0, 0, 2]>,<6,16,7,[0, 1, 0, 2]>,<4,16,8,[0, 0, 0, 0]>,<16,4,8,[0, 0, 0, 1]>,<16,13,8,[0, 0, 0, 2]>,<13,16,8,[0, 0, 0, 3]>,<3,11,9,[0, 0, 0, 0]>,<11,3,9,[0, 0, 1, 0]>,<11,9,9,[0, 0, 2, 0]>,<9,11,9,[0, 0, 3, 0]>,<3,7,10,[0, 0, 0, 0]>,<11,2,10,[0, 0, 1, 0]>,<10,9,10,[0, 0, 2, 0]>,<5,11,10,[0, 1, 2, 0]>,<3,10,11,[0, 0, 0, 0]>,<10,3,11,[0, 0, 1, 0]>,<7,9,11,[0, 1, 1, 0]>,<9,7,11,[0, 1, 2, 0]>,<2,11,12,[0, 0, 0, 0]>,<7,3,12,[0, 1, 0, 0]>,<11,5,12,[0, 1, 1, 0]>,<9,10,12,[0, 1, 2, 0]>,<3,6,13,[0, 0, 0, 0]>,<10,2,13,[0, 0, 1, 0]>,<6,9,13,[0, 1, 1, 0]>,<5,7,13,[0, 2, 1, 0]>,<2,7,14,[0, 0, 0, 0]>,<7,2,14,[0, 1, 0, 0]>,<10,5,14,[0, 1, 1, 0]>,<5,10,14,[0, 2, 1, 0]>,<2,10,15,[0, 0, 0, 0]>,<6,3,15,[0, 1, 0, 0]>,<7,5,15,[0, 2, 0, 0]>,<9,6,15,[0, 2, 1, 0]>,<2,6,16,[0, 0, 0, 0]>,<6,2,16,[0, 1, 0, 0]>,<6,5,16,[0, 2, 0, 0]>,<5,6,16,[0, 3, 0, 0]>,<4,3,17,[0, 0, 0, 0]>,<15,1,17,[0, 0, 0, 1]>,<9,13,17,[0, 0, 1, 1]>,<1,12,17,[1, 0, 1, 1]>,<3,4,18,[0, 0, 0, 0]>,<12,1,18,[0, 0, 1, 0]>,<13,9,18,[0, 0, 1, 1]>,<1,15,18,[1, 0, 1, 1]>,<4,9,19,[0, 0, 0, 0]>,<13,3,19,[0, 0, 0, 1]>,<3,13,19,[1, 0, 0, 1]>,<9,4,19,[1, 0, 1, 1]>,<4,2,20,[0, 0, 0, 0]>,<14,1,20,[0, 0, 0, 1]>,<5,13,20,[0, 1, 0, 1]>,<1,8,20,[1, 1, 0, 1]>,<2,4,21,[0, 0, 0, 0]>,<8,1,21,[0, 1, 0, 0]>,<13,5,21,[0, 1, 0, 1]>,<1,14,21,[1, 1, 0, 1]>,<4,5,22,[0, 0, 0, 0]>,<13,2,22,[0, 0, 0, 1]>,<2,13,22,[1, 0, 0, 1]>,<5,4,22,[1, 1, 0, 1]>];
Blocks := [<[2, 3, 5, 9, 16],[4, 6, 7, 10, 11, 13]>,<[4, 6, 7, 10, 11, 13],[2, 3, 5, 9, 16]>,<[1, 8, 12, 14, 15],[1, 8, 12, 14, 15]>];
DualPairs := [<1,2>];
OnlyCombo := [2, 2, 2];
// Stage B: fibre of KAS -> G_m^4 over the generic point of one stratum.
// Data header (prepended) defines: StratumId, N, E, P (list of free exponent
// vectors), NC, Entries (<row, col, k, eta-exponent>), Blocks (<rows, cols>),
// DualPairs (proven equal-rank block pairs), OnlyCombo ([] = all combos).
// For each block-rank combination (sum 6, r_i <= generic rank, r_i <= #cols-1,
// dual blocks equal) it decomposes
//   I = <c_k of rank-0 blocks> + (r_i+1)-minors of each block + 2x2 minors of
//       the relations confined to two generators (two-generator lemma)
// and prints every prime component on which each block has rank exactly r_i.
// Output is printed combination by combination, so a timeout keeps what finished.
SetColumns(0);
t0 := Realtime();
K<z> := CyclotomicField(N);
m := #P;
if m gt 0 then
    F := RationalFunctionField(K, m);
    AssignNames(~F, [ Sprintf("s%o", j) : j in [1..m] ]);
    eta := [ F!(z^E[i]) * &*[ F | F.j^P[j][i] : j in [1..m] ] : i in [1..4] ];
else
    F := K;
    eta := [ z^E[i] : i in [1..4] ];
end if;
R<[c]> := PolynomialRing(F, NC);
M := ZeroMatrix(R, 16, 16);
for t in Entries do M[t[1], t[2]] +:= c[t[3]] * &*[ eta[i]^t[4][i] : i in [1..4] ]; end for;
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
                &+[ r[i] : i in [1..#caps] ] eq 6 and forall{pr : pr in DualPairs | r[pr[1]] eq r[pr[2]]} ];
    printf "STRATUM %o NC=%o blocks=%o granks=%o caps=%o combos=%o\n", StratumId, NC,
        [ Sprintf("%ox%o", #b[1], #b[2]) : b in Blocks ], gr, caps, #combos;
end if;
mid := func< a, b | 4*(a-1) + b >;
two := [];
for a in [1..4], b in [a+1..4] do
    W := [ mid(x,y) : x in [a,b], y in [a,b] ];
    conf := [ i : i in [1..16] | not IsZero(M[i]) and forall{j : j in [1..16] | j in W or IsZero(M[i,j])} ];
    if #conf ge 2 then two cat:= Minors(Submatrix(M, conf, W), 2); end if;
end for;
for r in combos do
    t1 := Realtime();
    gens := two;
    for i in [1..#Bs] do
        if r[i] + 1 le Min(Nrows(Bs[i]), Ncols(Bs[i])) then gens cat:= Minors(Bs[i], r[i] + 1); end if;
        if r[i] eq 0 then gens cat:= [ c[k] : k in [1..NC] | exists{e : e in Eltseq(Bs[i]) | Degree(e, c[k]) gt 0} ]; end if;
    end for;
    comps := RadicalDecomposition(ideal< R | [ g : g in gens | g ne 0 ] >);
    nkeep := 0;
    for ci in [1..#comps] do
        Q := comps[ci];
        if Dimension(Q) le 0 then continue; end if;          // only the zero potential
        low := exists{i : i in [1..#Bs] | r[i] gt 0 and
                      forall{mm : mm in Minors(Bs[i], r[i]) | NormalForm(mm, Q) eq 0}};
        if low then continue; end if;
        zero := [ k : k in [1..NC] | NormalForm(c[k], Q) eq 0 ];
        nkeep +:= 1;
        printf "COMP %o %o %o dim=%o zero=%o\n", StratumId, r, ci, Dimension(Q), zero;
        for g in GroebnerBasis(Q) do printf "GEN %o %o %o %o\n", StratumId, r, ci, g; end for;
    end for;
    printf "COMBO %o %o components=%o kept=%o (%.1os)\n", StratumId, r, #comps, nkeep, Realtime(t1);
end for;
printf "STRATUM %o DONE (%.1os)\n", StratumId, Realtime(t0);
quit;
