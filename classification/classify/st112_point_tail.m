// st112_point_tail.m: appended to the first 20 lines of stageC/st112_411_10.m (rings + Gens); run in stageK/.
// A point of the component st112_[4,1,1]_10 (stage C timed out): s1 = S0, Veronese (a,b,c,d) for
// (c6,c7,c8,c10,c11,c13,c14,c15,c16,c17), c9 = c10, c12 = c14; then two of c1..c5 fixed, the rest solved.
// Then the algebra at that point: relations, dual Hilbert series, Nakayama, and the certificates.
w2 := func< a, b | (a-1)*D + b >;
load "../r_lib.m"; load "../nakayama_lib.m"; load "../qc_lib.m"; load "../doe_lib.m";
if not assigned PSEED then PSEED := 1; end if;
SetSeed(PSEED);
S0 := K!4;
R0<[cc]> := PolynomialRing(K, NC);
function SubS(g)
    cs := Coefficients(g); ms := Monomials(g);
    return &+[ R0 | (Evaluate(Numerator(cs[i]), [S0]) / Evaluate(Denominator(cs[i]), [S0])) * Monomial(R0, Exponents(ms[i])) : i in [1..#cs] ];
end function;
G0 := [ SubS(g) : g in Gens ];
R5<c1,c2,c3,c4,c5> := PolynomialRing(K, 5);
found := false;
for tr in [1..40] do
    a := Random([1..5]); b := Random([1..5]) * Random([-1,1]); c := Random([1..5]); d := Random([1..5]) * Random([-1,1]);
    if a*d - b*c eq 0 then continue; end if;
    ver := [ R5 | c1, c2, c3, c4, c5, a^2, a*b, b^2, a*c, a*c, a*d, b*d, b*c, b*d, c^2, c*d, d^2 ];
    I5 := ideal< R5 | [ Evaluate(g, ver) : g in G0 ] >;
    if tr eq 1 then printf "dim of the c1..c5 fibre over (s1, a, b, c, d): %o\n", Dimension(I5); end if;
    for pr in [ [3,1], [3,2], [3,4], [1,2], [1,4], [2,4] ] do
        v1 := Random([1..7]); v2 := Random([1..7]);
        I0 := I5 + ideal< R5 | R5.pr[1] - v1, R5.pr[2] - v2 >;
        if Dimension(I0) ne 0 then continue; end if;
        R5l := ChangeOrder(R5, "lex");
        I0l := ideal< R5l | [ R5l!g : g in Basis(I0) ] >;
        uni := [ g : g in GroebnerBasis(I0l) | #{ i : i in [1..5] | Degree(g, i) gt 0 } eq 1 ];
        fdeg := #uni gt 0 select [ Degree(f[1]) : f in Factorization(UnivariatePolynomial(uni[#uni])) ] else [];
        V := [ [ K | v[i] : i in [1..5] ] : v in Variety(I0l) ];
        printf "try %o (a,b,c,d)=%o fix c%o=%o c%o=%o: univariate factor degrees %o, rational points %o\n", tr, [a,b,c,d], pr[1], v1, pr[2], v2, fdeg, #V;
        if #V gt 0 then
            p5 := V[1];  found := true;
            pt := [ K | p5[1], p5[2], p5[3], p5[4], p5[5], a^2, a*b, b^2, a*c, a*c, a*d, b*d, b*c, b*d, c^2, c*d, d^2 ];
            break tr;
        end if;
    end for;
end for;
if not found then printf "NO RATIONAL POINT FOUND\n"; quit; end if;
assert forall{ g : g in G0 | Evaluate(g, pt) eq 0 };
printf "POINT s1=%o c=%o\n", S0, pt;
etaP := [ K!(-1)^E[i] * S0^P[1][i] : i in [1..D] ];
Mp := ZeroMatrix(K, NR, D^2);
for t in Entries do Mp[t[1], t[2]] +:= pt[t[3]] * &*[ etaP[i]^t[4][i] : i in [1..D] ]; end for;
printf "rank %o\n", Rank(Mp);
Rp := EchelonForm(Mp); Rp := Submatrix(Rp, 1, 1, Rank(Mp), D^2);
FA<x1,x2,x3,x4> := FreeAlgebra(K, D); xs := [x1,x2,x3,x4];
printf "RELATIONS:\n";
for r in [1..Nrows(Rp)] do printf "  %o\n", &+[ FA | Rp[r, j] * xs[(j-1) div D + 1] * xs[(j-1) mod D + 1] : j in [1..D^2] | Rp[r, j] ne 0 ]; end for;
H, fr := DualHF(Rp, D); printf "dual Hilbert %o Frobenius %o\n", H, fr;
okN, SN := Nakayama(Rp); printf "Nakayama ok=%o diag=%o\n", okN, okN select Diagonal(SN) else [];
okP, whyP := PBWSearch(Rp, D); printf "PBW %o %o\n", okP, whyP;
okC, whyC := CertReg(Rp, D, 3); printf "CertReg (PBW/degen/Ore) %o %o\n", okC, whyC;
qv, qi := QCTest(Rp); printf "QC %o %o\n", qv, qi;
okE, shE, wE := DOETest(Rp, 3); printf "DOE %o shape=%o %o\n", okE, shE, Join(wE, " | ");
// degree-1 normal element test at this point (stageNE_tail.m with Ft = K, Mg = the point's relations)
Ft := K; Mg := Rp; LamMax := 3; label := "112 411 10(point)"; t0 := Realtime();
load "../stageNE_tail.m";
