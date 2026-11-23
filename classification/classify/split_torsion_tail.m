// Split a stage-C component whose toric solve hit torsion (NO_POINT, "invariant factors > 1").
// Appended to the stage-C job's header (everything up to and including the Gens line): the component
// Q = ideal<R | Gens> is prime over F = Q(zeta_N)(s) but not geometrically irreducible -- its binomial
// part has a non-saturated lattice L (Smith invariant factors d_i > 1), and the coefficients on L_sat/L
// need d_i-th roots of kappa_i * s^k_i that are not in F.
// Field: Q(zeta_N2) with N2 the smallest multiple of N containing all needed d_i-th roots of the kappa_i
// (searched up to 8*N*lcm(d_i)), and s = t^Ls (Ls = lcm(d_i) if some s-exponent is not divisible by its
// d_i, else 1). Then RadicalDecomposition over F2 = Q(zeta_N2)(t); print each piece as a stage-C header:
//   SPLIT <label> N2=.. Ls=.. pieces=..
//   PIECE i  /  HDR N := N2; E := ..; P := ..;  /  GENS [ ... ]
// Since z = z2^(N2/N), s = t^Ls: eta_i = z2^(E[i]*N2/N) * t^(Ls*P[j][i]), so E2 = E*N2/N, P2 = Ls*P.
SetColumns(0);
label := Sprintf("%o %o %o", StratumId, Combo, CompId);
GBQ := GroebnerBasis(ideal< R | Gens >);
bins := [ g : g in GBQ | #Monomials(g) eq 2 ];
rows := []; avals := [];
for g in bins do
    mons := Monomials(g); cf := Coefficients(g);
    Append(~rows, [ Degree(mons[1], c[k]) - Degree(mons[2], c[k]) : k in [1..NC] ]);
    Append(~avals, -cf[2] / cf[1]);
end for;
if #rows eq 0 then printf "SPLIT %o none (no binomials)\n", label; quit; end if;
SmD, U0, W := SmithForm(Matrix(Integers(), #rows, NC, rows));
r := Rank(SmD); ds := [ Integers()!SmD[i,i] : i in [1..r] ];
vals := [ &*[ F | avals[j]^(Integers()!U0[i,j]) : j in [1..#rows] ] : i in [1..r] ];
tor := [ i : i in [1..r] | ds[i] gt 1 ];
if #tor eq 0 then printf "SPLIT %o none (saturated lattice)\n", label; quit; end if;
L := Lcm([ ds[i] : i in tor ]);
kaps := []; needS := false;
for i in tor do
    v := vals[i];
    if m gt 0 then
        num := Numerator(v); den := Denominator(v);
        if #Terms(num) ne 1 or #Terms(den) ne 1 then printf "SPLIT %o FAILED (torsion value not a monomial in s)\n", label; quit; end if;
        if exists{ j : j in [1..m] | (Degree(num, j) - Degree(den, j)) mod ds[i] ne 0 } then needS := true; end if;
        Append(~kaps, <ds[i], K!(LeadingCoefficient(num) / LeadingCoefficient(den))>);
    else
        Append(~kaps, <ds[i], K!v>);
    end if;
end for;
Ls := needS select L else 1;
N2 := 0;
for j in [1..8*L] do
    Kt := CyclotomicField(N * j);
    h := hom< K -> Kt | Kt.1^j >;
    X := PolynomialRing(Kt).1;
    if forall{ kp : kp in kaps | exists{ f : f in Factorization(X^kp[1] - h(kp[2])) | Degree(f[1]) eq 1 } } then N2 := N * j; break; end if;
end for;
if N2 eq 0 then printf "SPLIT %o FAILED (roots not cyclotomic up to N*%o: kappas %o)\n", label, 8*L, kaps; quit; end if;
K2 := CyclotomicField(N2); hK := hom< K -> K2 | K2.1^(N2 div N) >; AssignNames(~K2, ["z"]);
if m gt 0 then
    F2 := RationalFunctionField(K2, m); AssignNames(~F2, [ Sprintf("s%o", j) : j in [1..m] ]);
    PK := Parent(Numerator(F.1));
    hP := hom< PK -> F2 | hK, [ F2.j^Ls : j in [1..m] ] >;
    hF := func< x | hP(Numerator(x)) / hP(Denominator(x)) >;
else
    F2 := K2; hF := func< x | hK(x) >;
end if;
R2<[c2]> := PolynomialRing(F2, NC);
mapR := function(g)
    cs, ms := CoefficientsAndMonomials(g);
    return &+[ R2 | hF(cs[i]) * &*[ R2 | c2[k]^Degree(ms[i], c[k]) : k in [1..NC] ] : i in [1..#cs] ];
end function;
pieces := RadicalDecomposition(ideal< R2 | [ mapR(g) : g in GBQ ] >);
pieces := [ Q2 : Q2 in pieces | Dimension(Q2) ge 0 ];
printf "SPLIT %o N2=%o Ls=%o torsion=%o pieces=%o dims=%o (original dim %o)\n", label, N2, Ls, [ ds[i] : i in tor ],
    #pieces, [ Dimension(Q2) : Q2 in pieces ], Dimension(ideal< R | Gens >);
E2 := [ E[i] * (N2 div N) : i in [1..D] ];
P2 := [ [ Ls * x : x in P[j] ] : j in [1..m] ];
for i in [1..#pieces] do
    printf "PIECE %o\n", i;
    printf "HDR N := %o; E := %o; P := %o; NC := %o;\n", N2, E2, P2, NC;
    gb := GroebnerBasis(pieces[i]);
    printf "GENS [ ";
    for j in [1..#gb] do printf "%o%o", gb[j], j lt #gb select ", " else " ]\n"; end for;
end for;
quit;
