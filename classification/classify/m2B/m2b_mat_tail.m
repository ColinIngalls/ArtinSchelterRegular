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
// ---- m2B step 1 (matrix form, for building the minors in M2): print the blocks whose minors define
// the combo ideal (one block per proven dual pair, as in m2b_gens_tail.m), each row cleared of its
// s-denominators (a power-of-s row scaling: harmless, M2 saturates by s / sets s = s0), plus the
// coordinates forced to 0 by rank-0 blocks. M2 forms minors(r_i + 1, B_i). Variables as in
// m2b_gens_tail.m: v_1..v_m = s, v_{m+1}.. = c, zz = zeta_N if N > 2.
r := OnlyCombo;
dualSecond := { pr[2] : pr in DualPairs };
PR<[v]> := PolynomialRing(K, m + NC);
toPRd := function(g, d)   // g in R, d in F: the polynomial d*g in PR (d*g must have polynomial coefficients)
    cs, ms := CoefficientsAndMonomials(g);
    if #cs eq 0 then return PR!0; end if;
    if m eq 0 then
        return &+[ PR | PR!cs[i] * &*[ PR | v[m+k]^Degree(ms[i], c[k]) : k in [1..NC] ] : i in [1..#cs] ];
    end if;
    return &+[ PR | Evaluate(Numerator(cs[i] * d), [ v[j] : j in [1..m] ]) * &*[ PR | v[m+k]^Degree(ms[i], c[k]) : k in [1..NC] ] : i in [1..#cs] ];
end function;
printf "M2VARS %o %o %o\n", m, NC, N;
if N gt 2 then printf "M2CYC %o\n", Evaluate(CyclotomicPolynomial(N), PolynomialRing(Rationals()).1); end if;
zeros := {};
for i in [1..#Bs] do
    B := Bs[i];
    if r[i] eq 0 then zeros join:= { k : k in [1..NC] | exists{e : e in Eltseq(B) | Degree(e, c[k]) gt 0} }; continue; end if;
    if i in dualSecond or r[i] + 1 gt Min(Nrows(B), Ncols(B)) then continue; end if;
    printf "M2BLOCK %o %o %o %o\n", i, r[i], Nrows(B), Ncols(B);
    for a in [1..Nrows(B)] do
        d := F!1;
        if m gt 0 then
            dens := [ Denominator(x) : x in Coefficients(B[a,b]), b in [1..Ncols(B)] ];
            if #dens gt 0 then d := F!LCM(dens); end if;
        end if;
        printf "M2ROW [ ";
        for b in [1..Ncols(B)] do printf "%o%o", toPRd(B[a,b], d), b lt Ncols(B) select ", " else " ]\n"; end for;
    end for;
end for;
printf "M2ZERO %o\n", Sort(SetToSequence(zeros));
// two-generator lemma: the relations confined to {x_a, x_b}^2 have rank <= 1 (2x2 minors), used by
// m2b_step2.m2; rows cleared of s-denominators as above (ignored by m2b_primes_mat.m2)
for a in [1..D], b in [a+1..D] do
    W := [ mid(x,y) : x in [a,b], y in [a,b] ];
    conf := [ i : i in [1..NR] | not IsZero(M[i]) and forall{j : j in [1..D^2] | j in W or IsZero(M[i,j])} ];
    if #conf lt 2 then continue; end if;
    printf "M2TWO %o %o %o %o\n", a, b, #conf, #W;
    for i in conf do
        d := F!1;
        if m gt 0 then
            dens := [ Denominator(x) : x in Coefficients(M[i,j]), j in W ];
            if #dens gt 0 then d := F!LCM(dens); end if;
        end if;
        printf "M2ROW [ ";
        for jj in [1..#W] do printf "%o%o", toPRd(M[i, W[jj]], d), jj lt #W select ", " else " ]\n"; end for;
    end for;
end for;
quit;
