// Geometric-irreducibility evidence for a stage-C component (appended to its header incl. Gens):
// specialise s to random rationals (rank 3), projective scheme in P^(NC-1) over Q(zeta_N), slice by
// random hyperplanes down to a curve (Bertini), IsAbsolutelyIrreducible on the curve. Randomised:
// each attempt is reported separately (GEOM label s0 attempt verdict).
SetColumns(0);
label := Sprintf("%o %o %o", StratumId, Combo, CompId);
function RandomHyperplaneSection(X : Bound := 30)
    P := Ambient(X);
    R := CoordinateRing(P);
    n := Rank(R);
    coeffs := [Random(-Bound, Bound) : i in [1..n]];
    while &and[cf eq 0 : cf in coeffs] do
        coeffs := [Random(-Bound, Bound) : i in [1..n]];
    end while;
    lin := &+[coeffs[i]*R.i : i in [1..n]];
    return Scheme(P, DefiningIdeal(X) + ideal<R | lin>);
end function;

function SliceDownToCurve(X : MaxTries := 25)
    Y := X;
    tries := 0;
    while Dimension(Y) gt 1 and tries lt MaxTries do
        Y := RandomHyperplaneSection(Y);
        Y := ReducedSubscheme(Y);
        tries +:= 1;
    end while;
    error if Dimension(Y) ne 1,
        "SliceDownToCurve: failed to reach a curve after", MaxTries, "random slices.";
    comps := IrreducibleComponents(Y);
    curveComps := [comp : comp in comps | Dimension(comp) eq 1];
    error if #curveComps lt 1, "SliceDownToCurve: no 1-dimensional component survived.";
    error if #curveComps gt 1, "SliceDownToCurve:", #curveComps, "components survived -- reducible over base field.";
    return Curve(curveComps[1]);
end function;

/* d0=0 case added 2026-09-18: a 0-dimensional primary component's reduced
   scheme X0 is just a single (possibly non-rational) point; Curve(X0) is
   nonsensical there ("No appropriate curve found" -- confirmed crashing
   rank4_U3, deterministically, no slicing even attempted since this is
   hit before d0 is ever compared against 1). The correct, exact answer
   needs no randomization at all: a degree-1 point is a single kk-rational
   point and stays irreducible under any field extension; a degree>1 point
   is precisely a Galois orbit that splits into Degree(X0) distinct points
   over the algebraic closure, i.e. is geometrically reducible. */
function GeometricallyIrreducibleTest(X0 : NumSliceTries := 25)
    d0 := Dimension(X0);
    if d0 eq 0 then
        return Degree(X0) eq 1, d0;
    end if;
    if d0 gt 1 then
        probeCurve := SliceDownToCurve(X0 : MaxTries := NumSliceTries);
    else
        probeCurve := Curve(X0);
    end if;
    return IsAbsolutelyIrreducible(probeCurve), d0;
end function;
R0<[x]> := PolynomialRing(K, NC);
specialise := function(g, s0)
    cs, ms := CoefficientsAndMonomials(g);
    res := R0!0;
    for i in [1..#cs] do
        if m eq 0 then a := K!cs[i];
        else a := Evaluate(Numerator(cs[i]), [ K!b : b in s0 ]) / Evaluate(Denominator(cs[i]), [ K!b : b in s0 ]); end if;
        res +:= a * Monomial(R0, Exponents(ms[i]));
    end for;
    return res;
end function;
for trial in [1..2] do
    s0 := [ Rationals() | Random([2..40]) / Random([1..7]) : j in [1..m] ];
    sp := [ specialise(g, s0) : g in Gens ];
    X0 := Scheme(ProjectiveSpace(K, NC - 1), sp);
    for att in [1..3] do
        t1 := Realtime();
        ok, d0 := GeometricallyIrreducibleTest(X0);
        printf "GEOM %o s0=%o attempt %o: dim %o %o (%.1os)\n", label, s0, att, d0, ok select "ABS_IRREDUCIBLE" else "REDUCIBLE", Realtime(t1);
    end for;
end for;
quit;
