// stratum 119: rank 4, T = [[0, 0, 0, 1], [0, 0, 1, 0], [0, 0, 1, 1], [0, 0, 1, 3], [0, 0, 2, 2], [0, 0, 3, 1], [0, 3, 0, 1], [0, 3, 1, 0], [1, 2, 0, 1], [1, 2, 1, 0], [2, 1, 0, 1], [2, 1, 1, 0], [3, 0, 0, 1], [3, 0, 1, 0]], contains ref None
StratumId := 119; N := 3; E := [1, 1, 0, 0]; P := [];
NC := 22;
Entries := [<16,16,1,[0, 0, 0, 0]>,<11,11,2,[0, 0, 0, 0]>,<12,15,3,[0, 0, 0, 0]>,<15,12,3,[0, 0, 0, 1]>,<12,16,4,[0, 0, 0, 0]>,<16,12,4,[0, 0, 0, 1]>,<16,15,4,[0, 0, 0, 2]>,<15,16,4,[0, 0, 0, 3]>,<12,12,5,[0, 0, 0, 0]>,<16,11,5,[0, 0, 0, 1]>,<15,15,5,[0, 0, 0, 2]>,<11,16,5,[0, 0, 1, 2]>,<12,11,6,[0, 0, 0, 0]>,<15,11,6,[0, 0, 0, 1]>,<11,15,6,[0, 0, 1, 1]>,<11,12,6,[0, 0, 2, 1]>,<8,6,7,[0, 0, 0, 0]>,<14,6,7,[0, 0, 0, 1]>,<6,14,7,[0, 1, 0, 1]>,<6,8,7,[0, 2, 0, 1]>,<7,6,8,[0, 0, 0, 0]>,<10,6,8,[0, 0, 1, 0]>,<6,10,8,[0, 1, 1, 0]>,<6,7,8,[0, 2, 1, 0]>,<4,6,9,[0, 0, 0, 0]>,<14,2,9,[0, 0, 0, 1]>,<6,13,9,[0, 1, 0, 1]>,<5,8,9,[0, 2, 0, 1]>,<2,8,10,[0, 0, 0, 0]>,<8,2,10,[0, 1, 0, 0]>,<14,5,10,[0, 1, 0, 1]>,<5,14,10,[0, 2, 0, 1]>,<2,14,11,[0, 0, 0, 0]>,<6,4,11,[0, 1, 0, 0]>,<8,5,11,[0, 2, 0, 0]>,<13,6,11,[0, 2, 0, 1]>,<3,6,12,[0, 0, 0, 0]>,<10,2,12,[0, 0, 1, 0]>,<6,9,12,[0, 1, 1, 0]>,<5,7,12,[0, 2, 1, 0]>,<2,7,13,[0, 0, 0, 0]>,<7,2,13,[0, 1, 0, 0]>,<10,5,13,[0, 1, 1, 0]>,<5,10,13,[0, 2, 1, 0]>,<2,10,14,[0, 0, 0, 0]>,<6,3,14,[0, 1, 0, 0]>,<7,5,14,[0, 2, 0, 0]>,<9,6,14,[0, 2, 1, 0]>,<4,2,15,[0, 0, 0, 0]>,<14,1,15,[0, 0, 0, 1]>,<5,13,15,[0, 1, 0, 1]>,<1,8,15,[1, 1, 0, 1]>,<2,4,16,[0, 0, 0, 0]>,<8,1,16,[0, 1, 0, 0]>,<13,5,16,[0, 1, 0, 1]>,<1,14,16,[1, 1, 0, 1]>,<4,5,17,[0, 0, 0, 0]>,<13,2,17,[0, 0, 0, 1]>,<2,13,17,[1, 0, 0, 1]>,<5,4,17,[1, 1, 0, 1]>,<3,2,18,[0, 0, 0, 0]>,<10,1,18,[0, 0, 1, 0]>,<5,9,18,[0, 1, 1, 0]>,<1,7,18,[1, 1, 1, 0]>,<2,3,19,[0, 0, 0, 0]>,<7,1,19,[0, 1, 0, 0]>,<9,5,19,[0, 1, 1, 0]>,<1,10,19,[1, 1, 1, 0]>,<3,5,20,[0, 0, 0, 0]>,<9,2,20,[0, 0, 1, 0]>,<2,9,20,[1, 0, 1, 0]>,<5,3,20,[1, 1, 1, 0]>,<4,1,21,[0, 0, 0, 0]>,<13,1,21,[0, 0, 0, 1]>,<1,13,21,[1, 0, 0, 1]>,<1,4,21,[2, 0, 0, 1]>,<3,1,22,[0, 0, 0, 0]>,<9,1,22,[0, 0, 1, 0]>,<1,9,22,[1, 0, 1, 0]>,<1,3,22,[2, 0, 1, 0]>];
Blocks := [<[1, 2, 5, 6],[3, 4, 7, 8, 9, 10, 13, 14]>,<[3, 4, 7, 8, 9, 10, 13, 14],[1, 2, 5, 6]>,<[11, 12, 15, 16],[11, 12, 15, 16]>];
DualPairs := [<1,2>];
// Stage B: fibre of KAS -> G_m^4 over the generic point of one stratum.
// Data header (prepended) defines: StratumId, N, E, P (list of free exponent
// vectors), NC, Entries (<row, col, k, eta-exponent>), Blocks (<rows, cols>),
// DualPairs (proven equal-rank block pairs).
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
