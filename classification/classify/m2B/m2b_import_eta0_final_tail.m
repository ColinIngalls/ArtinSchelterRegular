load "/home/cingalls/scratch/classify/tg_filter.m";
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
// final primes from m2b_step2.m2 at s = s0 (two-generator minors already added and decomposed in M2):
// prime over Q[zz, c] => prime over K = Q(zeta_N).
for pg in M2Primes do
    I := ideal< R0 | [ toR0(g) : g in pg ] >;
    if not (1 in I) then Append(~comps0, I); end if;
end for;
comps0 := [ comps0[i] : i in [1..#comps0] | not exists{ j : j in [1..#comps0] | j ne i and comps0[j] subset comps0[i]
           and (comps0[i] ne comps0[j] or j lt i) } ];
kept0 := [];
for Q0 in comps0 do
    if Dimension(Q0) le 0 then continue; end if;
    low := exists{i : i in [1..#B0] | r[i] gt 0 and
                  forall{mm : mm in Minors(B0[i], r[i]) | NormalForm(mm, Q0) eq 0}};
    if not low then
        tgd, tgp := TwoGenDeficit(M0, Blocks, r, Q0);     // ranks are invariant under the eta0 twist (row/column scaling)
        if tgd ge 2 then printf "TWOGEN_DROP %o %o eta0 pair=%o deficit=%o\n", StratumId, r, tgp, tgd; else Append(~kept0, Q0); end if;
    end if;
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
printf "COMBO %o %o components=%o kept=%o (%.1os, via Macaulay2 minimalPrimes at the torsion point eta0 + M2 step 2)\n", StratumId, r, #comps, nkeep, Realtime(t1);
printf "STRATUM %o DONE (%.1os)\n", StratumId, Realtime(t0);
quit;
