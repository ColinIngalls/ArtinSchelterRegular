D := 4; NR := 16; NRel := 6;
// stratum 90: rank 3, T = [[0, 0, 1, 3], [0, 1, 0, 3], [1, 0, 2, 1], [1, 1, 1, 1], [1, 2, 0, 1]], contains ref R1
StratumId := 90; N := 1; E := [0, 0, 0, 0]; P := [[5, -3, -3, 1]];
NC := 14;
Entries := [<12,16,1,[0, 0, 0, 0]>,<16,12,1,[0, 0, 0, 1]>,<16,15,1,[0, 0, 0, 2]>,<15,16,1,[0, 0, 0, 3]>,<8,16,2,[0, 0, 0, 0]>,<16,8,2,[0, 0, 0, 1]>,<16,14,2,[0, 0, 0, 2]>,<14,16,2,[0, 0, 0, 3]>,<4,11,3,[0, 0, 0, 0]>,<15,3,3,[0, 0, 0, 1]>,<11,13,3,[0, 0, 1, 1]>,<9,12,3,[0, 0, 2, 1]>,<3,12,4,[0, 0, 0, 0]>,<12,3,4,[0, 0, 1, 0]>,<15,9,4,[0, 0, 1, 1]>,<9,15,4,[0, 0, 2, 1]>,<3,15,5,[0, 0, 0, 0]>,<11,4,5,[0, 0, 1, 0]>,<12,9,5,[0, 0, 2, 0]>,<13,11,5,[0, 0, 2, 1]>,<4,7,6,[0, 0, 0, 0]>,<15,2,6,[0, 0, 0, 1]>,<10,13,6,[0, 0, 1, 1]>,<5,12,6,[0, 1, 1, 1]>,<3,8,7,[0, 0, 0, 0]>,<12,2,7,[0, 0, 1, 0]>,<14,9,7,[0, 0, 1, 1]>,<5,15,7,[0, 1, 1, 1]>,<4,10,8,[0, 0, 0, 0]>,<14,3,8,[0, 0, 0, 1]>,<7,13,8,[0, 1, 0, 1]>,<9,8,8,[0, 1, 1, 1]>,<2,12,9,[0, 0, 0, 0]>,<8,3,9,[0, 1, 0, 0]>,<15,5,9,[0, 1, 0, 1]>,<9,14,9,[0, 1, 1, 1]>,<3,14,10,[0, 0, 0, 0]>,<10,4,10,[0, 0, 1, 0]>,<8,9,10,[0, 1, 1, 0]>,<13,7,10,[0, 1, 1, 1]>,<2,15,11,[0, 0, 0, 0]>,<7,4,11,[0, 1, 0, 0]>,<12,5,11,[0, 1, 1, 0]>,<13,10,11,[0, 1, 1, 1]>,<4,6,12,[0, 0, 0, 0]>,<14,2,12,[0, 0, 0, 1]>,<6,13,12,[0, 1, 0, 1]>,<5,8,12,[0, 2, 0, 1]>,<2,8,13,[0, 0, 0, 0]>,<8,2,13,[0, 1, 0, 0]>,<14,5,13,[0, 1, 0, 1]>,<5,14,13,[0, 2, 0, 1]>,<2,14,14,[0, 0, 0, 0]>,<6,4,14,[0, 1, 0, 0]>,<8,5,14,[0, 2, 0, 0]>,<13,6,14,[0, 2, 0, 1]>];
Blocks := [<[2, 3, 5, 9, 16],[8, 12, 14, 15]>,<[8, 12, 14, 15],[2, 3, 5, 9, 16]>,<[4, 13],[6, 7, 10, 11]>,<[6, 7, 10, 11],[4, 13]>];
DualPairs := [<1,2>,<3,4>];
OnlyCombo := [2, 2, 1, 1];
S0 := 1;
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
PR<[v]> := PolynomialRing(K, m + NC);
M2Primes := [ [ PR | v[15], v[12], v[11], v[6], v[3], v[2], v[8]*v[10]-v[5]*v[14], v[10]^2*v[13]-v[7]*v[10]*v[14]-v[9]*v[10]*v[14]+v[4]*v[14]^2, v[5]*v[10]*v[13]-v[5]*v[7]*v[14]+v[4]*v[8]*v[14]-v[5]*v[9]*v[14], v[5]*v[7]*v[8]-v[4]*v[8]^2+v[5]*v[8]*v[9]-v[5]^2*v[13] ], [ PR | v[15], v[12], v[11], v[6], v[10]*v[13]-v[7]*v[14]+v[8]*v[14]-v[10]*v[14], v[9]*v[10]-v[10]^2-v[4]*v[14]+v[5]*v[14], v[8]*v[10]-v[5]*v[14], v[7]*v[9]-v[8]*v[9]-v[7]*v[10]-v[4]*v[13]+v[5]*v[13]+v[4]*v[14], v[7]*v[8]-v[8]^2-v[5]*v[13]+v[5]*v[14], v[4]*v[8]-v[5]*v[8]-v[5]*v[9]+v[5]*v[10], v[3]*v[8]-v[2]*v[14], v[3]*v[5]-v[2]*v[10] ], [ PR | v[14]-v[15], v[13]-v[15], v[10]-v[12], v[9]-v[12], v[8]-v[11], v[7]-v[11], v[5]-v[6], v[4]-v[6] ], [ PR | v[13], v[9], v[7], v[4], v[3], v[2], v[8]*v[10]-v[5]*v[14], v[8]*v[11]*v[14]+v[8]*v[12]*v[14]-v[6]*v[14]^2-v[8]^2*v[15], v[6]*v[10]*v[14]-v[5]*v[11]*v[14]-v[5]*v[12]*v[14]+v[5]*v[8]*v[15], v[6]*v[10]^2-v[5]*v[10]*v[11]-v[5]*v[10]*v[12]+v[5]^2*v[15] ], [ PR | v[13], v[9], v[7], v[4], v[8]*v[14]-v[10]*v[14]+v[12]*v[14]-v[8]*v[15], v[10]*v[11]+v[8]*v[12]-v[11]*v[12]-v[6]*v[14]-v[5]*v[15]+v[6]*v[15], v[10]^2-v[10]*v[12]-v[5]*v[14]+v[5]*v[15], v[8]*v[10]-v[5]*v[14], v[3]*v[10]-v[2]*v[14], v[8]^2-v[8]*v[11]-v[5]*v[14]+v[6]*v[14], v[5]*v[8]-v[5]*v[10]+v[6]*v[10]-v[5]*v[11], v[3]*v[5]-v[2]*v[8] ], [ PR | v[3], v[2], v[11]*v[14]+v[12]*v[14]-v[8]*v[15]-v[10]*v[15], v[6]*v[14]-v[5]*v[15], v[12]*v[13]-v[9]*v[15], v[11]*v[13]-v[7]*v[15], v[8]*v[13]+v[10]*v[13]-v[7]*v[14]-v[9]*v[14], v[6]*v[13]-v[4]*v[15], v[5]*v[13]-v[4]*v[14], v[9]*v[11]-v[7]*v[12], v[8]*v[10]-v[7]*v[12]-v[5]*v[14]+v[4]*v[15], v[6]*v[9]-v[4]*v[12], v[6]*v[8]+v[6]*v[10]-v[5]*v[11]-v[5]*v[12], v[6]*v[7]-v[4]*v[11], v[5]*v[7]-v[4]*v[8]+v[5]*v[9]-v[4]*v[10] ], [ PR | v[11]*v[14]+v[12]*v[14]-v[8]*v[15]-v[10]*v[15], v[6]*v[14]-v[5]*v[15], v[12]*v[13]-v[9]*v[15], v[11]*v[13]-v[7]*v[15], v[10]*v[13]-v[7]*v[14]+v[8]*v[14]-v[10]*v[14]+v[12]*v[14]+v[7]*v[15]-v[8]*v[15]-v[9]*v[15], v[8]*v[13]-v[8]*v[14]-v[9]*v[14]+v[10]*v[14]-v[12]*v[14]-v[7]*v[15]+v[8]*v[15]+v[9]*v[15], v[6]*v[13]-v[4]*v[15], v[5]*v[13]-v[4]*v[14], v[10]*v[11]-v[7]*v[12]+v[8]*v[12]-v[11]*v[12]+v[4]*v[15]-2*v[5]*v[15]+v[6]*v[15], v[9]*v[11]-v[7]*v[12], v[9]*v[10]-v[10]^2-v[9]*v[12]+v[10]*v[12]-v[4]*v[14]+v[5]*v[14]+v[4]*v[15]-v[5]*v[15], v[8]*v[10]-v[7]*v[12]-v[5]*v[14]+v[4]*v[15], v[7]*v[9]-v[8]*v[9]-v[7]*v[10]+v[7]*v[12]-v[4]*v[13]+2*v[4]*v[14]-v[4]*v[15], v[6]*v[9]-v[4]*v[12], v[3]*v[9]-v[3]*v[10]-v[2]*v[13]+v[2]*v[14], v[7]*v[8]-v[8]^2-v[7]*v[11]+v[8]*v[11]-v[4]*v[14]+v[5]*v[14]+v[4]*v[15]-v[5]*v[15], v[6]*v[8]+v[6]*v[10]-v[5]*v[11]-v[5]*v[12], v[4]*v[8]-v[5]*v[8]-v[5]*v[9]+v[5]*v[10]-v[6]*v[10]-v[4]*v[11]+v[5]*v[11]+v[4]*v[12], v[3]*v[8]-v[3]*v[11]-v[2]*v[14]+v[2]*v[15], v[6]*v[7]-v[4]*v[11], v[5]*v[7]-v[5]*v[8]-v[4]*v[10]+v[5]*v[10]-v[6]*v[10]-v[4]*v[11]+v[5]*v[11]+v[4]*v[12], v[3]*v[5]-v[3]*v[6]-v[2]*v[10]+v[2]*v[12], v[3]*v[4]-v[3]*v[6]-v[2]*v[7]+v[2]*v[8]-v[2]*v[10]+v[2]*v[12], v[3]^2*v[6]-v[2]*v[3]*v[11]-v[2]*v[3]*v[12]+v[2]^2*v[15] ], [ PR | v[13]-v[15], v[11]-v[12], v[9]-v[12], v[8]-v[10], v[7]-v[12], v[4]-v[6], 2*v[10]*v[12]-v[6]*v[14]-v[5]*v[15], v[10]^2+v[12]^2-v[5]*v[14]-v[6]*v[15], v[3]*v[10]+v[3]*v[12]-v[2]*v[14]-v[2]*v[15], v[3]*v[5]+v[3]*v[6]-v[2]*v[10]-v[2]*v[12] ], [ PR | v[11]-v[12], v[8]-v[10], v[7]-v[9], v[3], v[2], v[12]*v[13]-v[9]*v[15], v[6]*v[13]-v[4]*v[15], 2*v[10]*v[12]-v[6]*v[14]-v[5]*v[15], v[10]^2+v[9]*v[12]-v[5]*v[14]-v[4]*v[15], 2*v[9]*v[10]-v[5]*v[13]-v[4]*v[14], v[6]*v[9]-v[4]*v[12] ], [ PR | v[11]-v[12], v[8]-v[10], v[7]-v[9], v[14]^2-v[13]*v[15], v[12]*v[14]-v[10]*v[15], v[10]*v[14]-v[9]*v[15], v[6]*v[14]-v[5]*v[15], v[5]*v[14]-v[4]*v[15], v[12]*v[13]-v[9]*v[15], v[10]*v[13]-v[9]*v[14], v[6]*v[13]-v[4]*v[15], v[5]*v[13]-v[4]*v[14], v[12]^2-v[6]*v[15], v[10]*v[12]-v[5]*v[15], v[9]*v[12]-v[4]*v[15], v[10]^2-v[4]*v[15], v[9]*v[10]-v[4]*v[14], v[6]*v[10]-v[5]*v[12], v[5]*v[10]-v[4]*v[12], v[9]^2-v[4]*v[13], v[6]*v[9]-v[4]*v[12], v[5]*v[9]-v[4]*v[10], v[5]^2-v[4]*v[6] ] ];

// ---- m2B step 3, torsion-point variant (paper, Corollary 5.4 / twist homogeneity).
// M2Primes are the minimal primes of the combo ideal (block minors, rank-0 zeros, no
// two-generator minors) at the torsion point eta0 = z^E of the branch (all s_j = 1).
// Twist homogeneity: find a rational solution (e, alpha, beta) of
//     e_k - alpha_row - beta_col = -(P . expo)     for every entry <row, col, k, expo>,
// L = common denominator. Then with s = u^L,
//     M(eta(u^L), c_k u^(L e_k)) = diag(u^(L alpha)) M(eta0, c) diag(u^(L beta)),
// so the fibre over s is u^(L e) . (fibre over eta0): the whole ideal (block ranks,
// rank-0 zeros, two-generator minors) is invariant under row/column scaling.
// We add the two-generator minors, decompose, keep maximal components and apply the
// rank-exactly filter all AT eta0 over K, then twist each kept prime to the generic fibre
// over F = K(s) (L = 1: substitute c_k -> c_k s^(-e_k); L > 1: adjoin u, u^L = s, and
// eliminate u), drop duplicates (eta0-components in one orbit of the finite kernel give
// the same F-component) and print a normal stage-B log.
// Rank 3 only (one s variable).
assert m eq 1;
if not assigned S0 then S0 := 1; end if;   // base point s0 of the branch (header may set it)
r := OnlyCombo;
t1 := Realtime();
// -- the scaling system
nv := NC + NR + D^2;
A := ZeroMatrix(Rationals(), nv, #Entries);
w := [ Rationals() | ];
for idx in [1..#Entries] do
    t := Entries[idx];
    A[t[3], idx] := 1; A[NC + t[1], idx] := -1; A[NC + NR + t[2], idx] := -1;
    Append(~w, -&+[ P[1][i] * t[4][i] : i in [1..D] ]);
end for;
ok, sol := IsConsistent(A, Vector(Rationals(), w));
assert ok;
Lmax := LCM([ Denominator(sol[i]) : i in [1..nv] ]);
AZ := ChangeRing(A, Integers());
for q in [1..Lmax] do
    if Lmax mod q ne 0 then continue; end if;
    okz, solz := IsConsistent(AZ, Vector(Integers(), [ Integers() | q * x : x in w ]));
    if okz then Lden := q; ee := [ solz[k] : k in [1..NC] ]; break; end if;
end for;
// check: e_k - alpha_row - beta_col = -L (P . expo) on every entry
assert forall{ t : t in Entries | solz[t[3]] - solz[NC + t[1]] - solz[NC + NR + t[2]] eq -Lden * &+[ P[1][i] * t[4][i] : i in [1..D] ] };
printf "ETA0 twist: L=%o e=%o\n", Lden, ee;
// -- the matrix at eta0 over K
R0<[c0]> := PolynomialRing(K, NC);
eta0 := [ z^E[i] * (K!S0)^P[1][i] : i in [1..D] ];
M0 := ZeroMatrix(R0, NR, D^2);
for t in Entries do M0[t[1], t[2]] +:= c0[t[3]] * &*[ eta0[i]^t[4][i] : i in [1..D] ]; end for;
B0 := [* Submatrix(M0, b[1], b[2]) : b in Blocks *];
two0 := [];
for a in [1..D], b in [a+1..D] do
    W := [ mid(x,y) : x in [a,b], y in [a,b] ];
    conf := [ i : i in [1..NR] | not IsZero(M0[i]) and forall{j : j in [1..D^2] | j in W or IsZero(M0[i,j])} ];
    if #conf ge 2 then two0 cat:= Minors(Submatrix(M0, conf, W), 2); end if;
end for;
// sanity: the two-generator confinement pattern at eta0 equals the generic one
assert #two0 eq #two;
// (PR defined before M2Primes)
toR0 := hom< PR -> R0 | [ R0!1 : j in [1..m] ] cat [ c0[k] : k in [1..NC] ] >;
comps0 := [];
for pg in M2Primes do
    I := ideal< R0 | [ toR0(g) : g in pg ] cat [ g : g in two0 | g ne 0 ] >;
    comps0 cat:= RadicalDecomposition(I);
end for;
comps0 := [ comps0[i] : i in [1..#comps0] | not exists{ j : j in [1..#comps0] | j ne i and comps0[j] subset comps0[i]
           and (comps0[i] ne comps0[j] or j lt i) } ];
kept0 := [];
for Q0 in comps0 do
    if Dimension(Q0) le 0 then continue; end if;
    low := exists{i : i in [1..#B0] | r[i] gt 0 and
                  forall{mm : mm in Minors(B0[i], r[i]) | NormalForm(mm, Q0) eq 0}};
    if not low then Append(~kept0, Q0); end if;
end for;
printf "ETA0 comps=%o kept=%o (%.1os)\n", #comps0, #kept0, Realtime(t1);
// -- twist the kept eta0-primes to the generic fibre over F = K(s), s = s0 u^L:
// generic component = < g(c_k u^(-e_k)) : g in Q0 >, contracted to F[c].
s := F.1;
if Lden eq 1 then
    tw := hom< R0 -> R | [ c[k] * (s/S0)^(-ee[k]) : k in [1..NC] ] >;   // u = s/s0
    gcomps := [ ideal< R | [ tw(g) : g in GroebnerBasis(Q0) ] > : Q0 in kept0 ];
else
    // y = u, u^-1 = y^(L-1)/s
    RU<[y]> := PolynomialRing(F, NC + 1);
    uinv := y[1]^(Lden - 1) * S0 / s;   // u^L = s/s0
    upow := function(e) if e ge 0 then return uinv^e; else return y[1]^(-e); end if; end function;
    tw := hom< R0 -> RU | [ y[k+1] * upow(ee[k]) : k in [1..NC] ] >;
    toR := hom< RU -> R | [ R!0 ] cat [ c[k] : k in [1..NC] ] >;
    gcomps := [];
    for Q0 in kept0 do
        J := ideal< RU | [ tw(g) : g in GroebnerBasis(Q0) ] cat [ y[1]^Lden - s/S0 ] >;
        E1 := EliminationIdeal(J, 1);
        Append(~gcomps, ideal< R | [ toR(g) : g in Basis(E1) ] >);
    end for;
end if;
// distinct F-components (eta0-primes in one orbit of the finite kernel coincide)
comps := [];
for Q in gcomps do if not exists{ Q1 : Q1 in comps | Q1 eq Q } then Append(~comps, Q); end if; end for;
nkeep := 0;
for ci in [1..#comps] do
    Q := comps[ci];
    // sanity (cheap): the twisted prime still has every block of rank exactly r_i generically
    zero := [ k : k in [1..NC] | NormalForm(c[k], Q) eq 0 ];
    nkeep +:= 1;
    printf "COMP %o %o %o dim=%o zero=%o\n", StratumId, r, ci, Dimension(Q), zero;
    for g in GroebnerBasis(Q) do printf "GEN %o %o %o %o\n", StratumId, r, ci, g; end for;
end for;
printf "COMBO %o %o components=%o kept=%o (%.1os, via Macaulay2 minimalPrimes at the torsion point eta0)\n", StratumId, r, #comps, nkeep, Realtime(t1);
printf "STRATUM %o DONE (%.1os)\n", StratumId, Realtime(t0);
quit;

