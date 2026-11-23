// appended after the REL lines of a stage-C script (needs Eg, Ft, NRel, D, z, N, label; header gives MM, TW, NUP)
Fspec := CoefficientRing(Ft);
nv := Rank(Ft);
ok := false; tries := 0;
while not ok and tries lt 20 do
    tries +:= 1;
    vals := [ Fspec!Random([2..60]) : i in [1..nv] ];
    try
        Es := Matrix(Fspec, NRel, D^2, [ Evaluate(Eg[i,j], vals) : j in [1..D^2], i in [1..NRel] ]);
        ok := Rank(Es) eq NRel;
    catch e
        ok := false;
    end try;
end while;
printf "AUTSPEC %o vals=%o tries=%o field_degree=%o\n", label, vals, tries, AbsoluteDegree(Fspec);
P1<X> := PolynomialRing(Fspec);
om := 0; fac := Factorization(X^(MM div N) - Fspec!z);
for ff in fac do
    if Degree(ff[1]) eq 1 then cand := -Coefficient(ff[1], 0); else L2 := ext< Fspec | ff[1] >; cand := L2.1; end if;
    if forall{p : p in PrimeDivisors(MM) | cand^(MM div p) ne 1} then om := cand; break; end if;
end for;
assert om ne 0;
K2 := Parent(om);
Es2 := ChangeRing(Es, K2);
for ti in [1..#TW] do
    th := TW[ti]; nup := NUP[ti];
    Et := Es2;
    for r in [1..NRel], a in [1..D], b in [1..D] do
        Et[r, (a-1)*D + b] := Es2[r, (a-1)*D + b] * om^(-th[b]);
    end for;
    Q := KernelMatrix(Transpose(Et));
    PR := PolynomialRing(K2, D^2 + 2);
    allowed := func< a, b | nup[a] eq nup[b] >;
    sig := Matrix(PR, D, D, [ allowed(a, b) select PR.((a-1)*D + b) else PR!0 : b in [1..D], a in [1..D] ]);
    E := ChangeRing(Q, PR) * KroneckerProduct(sig, sig) * Transpose(ChangeRing(Et, PR));
    zer := [ PR.((a-1)*D + b) : a in [1..D], b in [1..D] | not allowed(a, b) ];
    I := ideal< PR | Eltseq(E) cat [ Determinant(sig) * PR.(D^2+1) - 1 ] cat zer >;
    offd := [ <a, b> : a in [1..D], b in [1..D] | a ne b and allowed(a, b) ];
    bad := [ ab : ab in offd | not (PR!1 in (I + ideal< PR | PR.((ab[1]-1)*D + ab[2]) * PR.(D^2+2) - 1 >)) ];
    printf "AUTTWIST %o twist=%o nu'=%o/%o dimAut=%o offdiag_allowed=%o nondiagonal=%o\n",
        label, th, nup, MM, Dimension(I) - 1, #offd, bad;
end for;
printf "AUTDONE %o\n", label;
quit;
