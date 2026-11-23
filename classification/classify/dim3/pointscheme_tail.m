// ---- point-scheme tail (dim 3), appended to a stage-C candidate job
// (DoHilbert := false).  Multilinearise the generic relations
//   sum c_ik x_i x_k  ->  sum c_ik a_i b_k   ((1,1)-forms on P^2 x P^2),
// Gamma = V(forms) saturated by (a) and (b).  Projections:
//   E1 = V(det M1(a)) with forms = M1(a) b,  E2 = V(det M2(b)) with forms = M2(b) a.
// Then SchemeGraphMap(E1, E2, I_Gamma) and IsInvertible (ATV: Gamma = graph of an
// automorphism sigma: E1 -> E2; E1 = P^2 when the determinant vanishes identically).
Eg0 := EchelonForm(Mg);                      // generic point, never the random specialisation
nrel := Rank(Eg0);
R6<a1,a2,a3,b1,b2,b3> := PolynomialRing(Ft, 6, "grevlex");
A := [a1,a2,a3]; B := [b1,b2,b3];
forms := [ &+[ R6 | Eg0[r,j] * A[(j-1) div D + 1] * B[(j-1) mod D + 1] : j in [1..D^2] ] : r in [1..nrel] ];
printf "PS %o nrel=%o params=%o\n", label, nrel, Type(Ft) eq FldFunRat select Rank(Ft) else 0;
for f in forms do printf "PSFORM %o %o\n", label, f; end for;

// I : (g_1..g_k)^oo = intersection of the I : g_i^oo
SatBy := func< I, gs | &meet[ Saturation(I, g) : g in gs ] >;
IG := SatBy(SatBy(ideal< R6 | forms >, A), B);
printf "PSGAMMA %o dim=%o (projective) ngens=%o\n", label, Dimension(IG) - 2, #Basis(IG);

M1 := Matrix(R6, nrel, 3, [ &+[ R6 | MonomialCoefficient(forms[r], A[i]*B[k]) * A[i] : i in [1..3] ] : k in [1..3], r in [1..nrel] ]);
M2 := Matrix(R6, nrel, 3, [ &+[ R6 | MonomialCoefficient(forms[r], A[i]*B[k]) * B[k] : k in [1..3] ] : i in [1..3], r in [1..nrel] ]);
det1 := Determinant(M1); det2 := Determinant(M2);
// det2 is a form in b; rewrite it in a to compare with det1
det2a := Evaluate(det2, [0,0,0] cat A);

// factor a form over the coefficient field: clear the parameter denominators,
// factor over Kb[params, coords], drop factors free of the coordinates (units of Ft)
if Type(Ft) eq FldFunRat then np := Rank(Ft); Kb := BaseRing(Ft); else np := 0; Kb := Ft; end if;
PF := PolynomialRing(Kb, np + 3);
CoordDeg := func< h | Max([ &+Exponents(mm)[np+1..np+3] : mm in Monomials(h) ]) >;
function FactorForm(f)   // f in R6, a form in a1..a3 -> [ <coord degree, multiplicity, factor> ]
    cs, ms := CoefficientsAndMonomials(f);
    den := LCM([ Denominator(c) : c in cs ]);
    toPF := func< p | np eq 0 select PF!p else Evaluate(p, [ PF.i : i in [1..np] ]) >;
    g := &+[ PF | toPF(np eq 0 select cs[k] * den else Numerator(cs[k] * den))
                  * &*[ PF | PF.(np+i)^Degree(ms[k], A[i]) : i in [1..3] ] : k in [1..#cs] ];
    return [ <CoordDeg(fa[1]), fa[2], fa[1]> : fa in Factorization(g) | CoordDeg(fa[1]) gt 0 ];
end function;

P2a<u1,u2,u3> := ProjectiveSpace(Ft, 2);
P2b<v1,v2,v3> := ProjectiveSpace(Ft, 2);
fs := [];
if det1 eq 0 then
    printf "PSE %o E1 = P^2 (det identically 0)\n", label;
    X := P2a;
else
    printf "PSE %o E1: deg %o, E2 = E1 as a subscheme: %o\n", label, TotalDegree(det1),
        IsDivisibleBy(det1, det2a) and IsDivisibleBy(det2a, det1);
    try
        fs := FactorForm(det1);
        printf "PSFACT %o E1 factors (degree, multiplicity): %o\n", label, [ <t[1], t[2]> : t in fs ];
        for t in fs do printf "PSFACTOR %o mult %o: %o\n", label, t[2], t[3]; end for;
    catch err
        printf "PSFACT %o ERROR %o\n", label, err`Object;
    end try;
    X := Scheme(P2a, Evaluate(det1, [u1,u2,u3,0,0,0]));
    // singular scheme of E1: V(det, d det/d a_i); its degree = total Tjurina number
    // (smooth 0, node 1, cusp 2, conic+secant 2, conic+tangent 3, triangle 3, 3 concurrent lines 4)
    R3 := PolynomialRing(Ft, 3, "grevlex");
    d3 := Evaluate(det1, [R3.1, R3.2, R3.3, 0, 0, 0]);
    Jac := ideal< R3 | [d3] cat [ Derivative(d3, i) : i in [1..3] ] >;
    hp := HilbertPolynomial(Jac);
    printf "PSSING %o singular scheme of E1: dim %o, degree %o\n", label, Degree(hp), Degree(hp) le 0 select Integers()!Evaluate(hp, 0) else -1;
end if;
if det2 eq 0 then
    Y := P2b;
else
    Y := Scheme(P2b, Evaluate(det2, [0,0,0,v1,v2,v3]));
end if;
if det1 ne 0 then printf "PSE2 %o E2: %o\n", label, Evaluate(det2, [0,0,0] cat A); end if;
printf "PSDET %o E1: %o\n", label, det1;

// Gamma is the graph of an isomorphism E1 -> E2 iff M1(a) has rank exactly 2 on E1
// and M2(b) has rank exactly 2 on E2 (ATV nondegeneracy): the fibres of both
// projections are then single reduced points, i.e. both projections are isomorphisms.
// Rank <= 1 loci = V(2x2 minors); empty in P^2 <=> affine dimension <= 0.
tG := Realtime();
bad1 := Dimension(ideal< R6 | Minors(M1, 2) cat B >);
bad2 := Dimension(ideal< R6 | Minors(M2, 2) cat A >);
printf "PSRANK1 %o dim of rank<=1 locus: in P^2_a %o, in P^2_b %o\n", label, bad1 - 1, bad2 - 1;
printf "PSISO %o Gamma = graph of an isomorphism E1 -> E2: %o (%.1os)\n", label, bad1 le 0 and bad2 le 0, Realtime(tG);
// sigma(a) = ker M1(a): the columns of Adjoint(M1) (quadrics), not all zero on any component of E1
AdjM1 := Adjoint(M1);
for k in [1..3] do
    col := [ AdjM1[i,k] : i in [1..3] ];
    if exists{ c : c in col | c ne 0 } then
        printf "PSSIGMA %o column %o: b = %o\n", label, k, col;
    end if;
end for;
// cross-check with Magma's graph maps (birationality test, needs E1 irreducible)
if det1 ne 0 and #fs eq 1 and fs[1][2] eq 1 then
    try
        phi := SchemeGraphMap(X, Y, IG : Saturated := true);
        printf "PSBIRAT %o SchemeGraphMap birational: %o\n", label, IsInvertible(phi);
    catch err
        printf "PSBIRAT %o ERROR %o\n", label, err`Object;
    end try;
end if;
printf "PSDONE %o (%.1os)\n", label, Realtime(t0);
quit;
