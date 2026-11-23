// ---- stage N tail: Hochschild cohomology of the Beilinson algebra nabla A at the generic point,
// the map HH^2(A)_0 -> HH^2(nabla A) and the Kodaira-Spencer map of the family into
// HH^2(nabla A) (nabla_lib.m).  Appended to a stage-C candidate job (DoHilbert := false).
// Same relation basis (independent rows of Mg) and tangent vectors (Ft variables, and the
// stratum parameters s_j when they sit in the base field) as the stage-KS tail, so
// HH2(A)_0 and the KS rank into it must agree with KSVERDICT (cross-check).
// NABLA_COMPONENT: KS onto HH^2(nabla A), i.e. the family of Beilinson algebras is (first-order)
// a component of the deformations of nabla A -- the moduli of A up to twisting systems /
// derived equivalence of the Beilinson algebra.  Twist directions die in HH^2(nabla A).
load "nabla_lib.m";
tN := Realtime();
sel := []; Msel := ZeroMatrix(Ft, 0, D^2);
for i in [1..NR] do
    M2 := VerticalJoin(Msel, Submatrix(Mg, i, 1, 1, D^2));
    if Rank(M2) gt #sel then Append(~sel, i); Msel := M2; end if;
    if #sel eq NRel then break; end if;
end for;
function DerivS(x, j)
    num := Numerator(x); den := Denominator(x);
    dp := function(f)
        cs := Coefficients(f); ms := Monomials(f);
        return &+[ Parent(f) | Derivative(cs[k], j) * ms[k] : k in [1..#cs] ];
    end function;
    return (Ft!dp(num) * Ft!den - Ft!num * Ft!dp(den)) / Ft!den^2;
end function;
derivs := [ func< x | Derivative(x, k) > : k in [1..Rank(Ft)] ];
if m gt 0 and not (Ft cmpeq F) and Type(BaseRing(Ft)) eq FldFunRat and BaseRing(Ft) cmpeq F then
    derivs cat:= [ func< x | DerivS(x, j) > : j in [1..m] ];
end if;
dRs := [ [ [ dd(Msel[i, j]) : j in [1..D^2] ] : i in [1..NRel] ] : dd in derivs ];
h, hA, img, ksA, ksN := NablaHH(Msel, dRs);
nv := ksN eq h[3] select "NABLA_COMPONENT" else "NOT_NABLA_COMPONENT";
printf "NVERDICT %o %o HHnabla=%o HH2A0=%o image=%o KSrank_A=%o KSrank_nabla=%o params=%o (%.1os)\n",
    label, nv, h, hA, img, ksA, ksN, #derivs, Realtime(tN);
quit;
