// final1122 item 3: specialise the generic point (Ft = nested rational function field) at random integers
// (SPSEED) and continue every tail AT THAT EXACT POINT: Ft := number field, Mg := specialised relation matrix.
// A certificate at the point p (with H_{A_p^!} = (1+t)^4, checked by the K tail at p) makes the generic member
// Koszul (Thm 8.3.1); the Frobenius property is the generic stage-K check.
SetSeed(SPSEED);
spvals := [* *]; LL := Ft;
while Type(LL) eq FldFunRat do
    Append(~spvals, [ BaseRing(LL)!Random([1..60]) : j in [1..Rank(LL)] ]); LL := BaseRing(LL);
end while;
function SpX(x)
    lev := 1;
    while Type(Parent(x)) eq FldFunRat do
        d := Evaluate(Denominator(x), spvals[lev]); error if d eq 0, "spec hits a denominator";
        x := Evaluate(Numerator(x), spvals[lev]) / d; lev +:= 1;
    end while;
    return LL!x;
end function;
MgP := Matrix(LL, NR, D^2, [ [ SpX(Mg[i, j]) : j in [1..D^2] ] : i in [1..NR] ]);
assert Rank(MgP) eq NRel;
printf "SPECPOINT %o %o\n", label, spvals;
Ft := LL; Mg := MgP;
