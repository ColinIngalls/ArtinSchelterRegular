load "/home/cingalls/scratch/classify/tg_filter.m";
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
// ---- m2B step 3: import Macaulay2's minimal primes (of the ideal WITHOUT the two-generator-lemma
// minors), add those minors to each prime, over Q[zz, s, c] (dominant over the
// s-torus), split each over F = K(s) (Galois conjugates) and filter exactly like stage B.
PR<[v]> := PolynomialRing(K, m + NC);
toR := hom< PR -> R | [ R!F.j : j in [1..m] ] cat [ c[k] : k in [1..NC] ] >;
r := OnlyCombo;
t1 := Realtime();
comps := [];
// final primes from m2b_step2.m2 (two-generator minors already added and decomposed in M2): prime over
// Q[zz, s, c] => prime over F = K(s) after localizing, unless it contains a nonzero polynomial in s
// alone (does not dominate the s-line) -> unit ideal over F, dropped.
for pg in M2Primes do
    I := ideal< R | [ toR(g) : g in pg ] >;
    if not (1 in I) then Append(~comps, I); end if;
end for;
// keep the maximal components only (P + two can give primes contained in another's)
comps := [ comps[i] : i in [1..#comps] | not exists{ j : j in [1..#comps] | j ne i and comps[j] subset comps[i]
           and (comps[i] ne comps[j] or j lt i) } ];
nkeep := 0;
for ci in [1..#comps] do
    Q := comps[ci];
    if Dimension(Q) le 0 then continue; end if;
    low := exists{i : i in [1..#Bs] | r[i] gt 0 and
                  forall{mm : mm in Minors(Bs[i], r[i]) | NormalForm(mm, Q) eq 0}};
    if low then continue; end if;
    tgd, tgp := TwoGenDeficit(M, Blocks, r, Q);
    if tgd ge 2 then printf "TWOGEN_DROP %o %o %o pair=%o deficit=%o\n", StratumId, r, ci, tgp, tgd; continue; end if;
    zero := [ k : k in [1..NC] | NormalForm(c[k], Q) eq 0 ];
    nkeep +:= 1;
    printf "COMP %o %o %o dim=%o zero=%o\n", StratumId, r, ci, Dimension(Q), zero;
    for g in GroebnerBasis(Q) do printf "GEN %o %o %o %o\n", StratumId, r, ci, g; end for;
end for;
printf "COMBO %o %o components=%o kept=%o (%.1os, via Macaulay2 minimalPrimes + M2 step 2)\n", StratumId, r, #comps, nkeep, Realtime(t1);
printf "STRATUM %o DONE (%.1os)\n", StratumId, Realtime(t0);
quit;
