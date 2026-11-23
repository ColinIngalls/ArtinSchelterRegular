// Shared helpers for stage D: specialise an algebra defined over a (possibly
// nested) rational function field at fixed integer values, adjoin i = sqrt(-1),
// and compute the Bhatoy-Ingalls discrete invariants.

SpecVals := [ 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73 ];

// depth of nested rational function fields above a number field
function FieldDepth(Fld)
    d := 0; B := Fld;
    while Type(B) eq FldFunRat do d +:= 1; B := BaseRing(B); end while;
    return d;
end function;

// specialise x (element of nested rational function fields) with value offset `off`
function SpecElt(x, off)
    Fld := Parent(x);
    if Type(Fld) ne FldFunRat then return x; end if;
    lev := FieldDepth(Fld);
    num := Numerator(x); den := Denominator(x);
    n := Rank(Parent(num));
    vals := [ BaseRing(Fld)!SpecVals[((10*lev + j + off - 1) mod #SpecVals) + 1] : j in [1..n] ];
    if n eq 1 and Type(Parent(num)) eq RngUPol then
        a := Evaluate(num, vals[1]); b := Evaluate(den, vals[1]);
    else
        a := Evaluate(num, vals); b := Evaluate(den, vals);
    end if;
    error if b eq 0, "SPEC_ZERO_DENOMINATOR";
    return SpecElt(a / b, off);
end function;

function BaseNumberField(Fld)
    B := Fld;
    while Type(B) eq FldFunRat do B := BaseRing(B); end while;
    return B;
end function;

// field containing Kb and i
function WithI(Kb)
    if Type(Kb) eq FldRat then
        return CyclotomicField(4);
    end if;
    ok, r := IsSquare(Kb!(-1));
    if ok then return Kb; end if;
    X := PolynomialRing(Kb).1;
    return ext< Kb | X^2 + 1 >;
end function;

// relations: sequence of <coef, a, b> triples per relation, coefficients in Kb.
function MakeAlgebra(Kb, relsData)
    FA<xx1,xx2,xx3,xx4> := FreeAlgebra(Kb, 4);
    xs := [xx1, xx2, xx3, xx4];
    rels := [ &+[ FA | Kb!t[1] * xs[t[2]] * xs[t[3]] : t in r ] : r in relsData ];
    return <Kb, FA, rels, xs>;
end function;

function InvX400(alg)
    Kb := alg[1]; FA := alg[2]; rels := alg[3]; xs := alg[4];
    w := superpotential(alg);
    P3<X1,X2,X3,X4> := ProjectiveSpace(Kb, 3);
    CR := CoordinateRing(P3);
    f := CR!0;
    for idx in [1..#Terms(w)] do
        t := Terms(w)[idx];
        cf := Coefficients(t)[1];
        mon := Monomials(t)[1];
        seq := ElementToSequence(mon);
        f +:= cf * &*[ CR.v : v in seq ];
    end for;
    if f eq 0 then return "zero symmetric part"; end if;
    X := Scheme(P3, [f]);
    return [* [[Dimension(p), Degree(p)] : p in PrimaryComponents(X)],
              [[Dimension(p), Degree(p)] : p in PrimaryComponents(ReducedSubscheme(X))],
              [[Dimension(p), Degree(p)] : p in PrimaryComponents(SingularSubscheme(X))],
              [[Dimension(p), Degree(p)] : p in PrimaryComponents(ReducedSubscheme(SingularSubscheme(X)))] *];
end function;
