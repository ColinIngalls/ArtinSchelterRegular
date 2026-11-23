// ---- stage NE_gen tail (final1122 item 5): normal element z = x_k + t x_l at the GENERIC point (over Ft), then the
// Ore-degeneration search of stageDOM_gen_tail.m in the basis with x_l replaced by z.  (Appended after the K and R
// tails, final quit removed; then stageDOM_gen_tail.m follows with Rb overwritten.)
tNE := Realtime();
Rb0 := EchelonForm(Mg); Rb0 := Submatrix(Rb0, 1, 1, NRel, D^2);
Ann := KernelMatrix(Transpose(Rb0));                             // (D^2-NRel) x D^2, Ann v = 0 iff v in R
PT<t> := PolynomialRing(Ft);
AnnT := ChangeRing(Ann, PT);
e := func< i | [ PT | (j eq i) select 1 else 0 : j in [1..D] ] >;
tens := func< u, v | Matrix(PT, D^2, 1, [ u[(j-1) div D + 1] * v[(j-1) mod D + 1] : j in [1..D^2] ]) >;
nefound := false; zvec := []; nekl := <0,0>;
for k in [1..D] do for l in [1..D] do
    if k eq l then continue; end if;
    zv := [ PT | (j eq k) select 1 else ((j eq l) select t else 0) : j in [1..D] ];
    g := PT!0;
    for i in [1..D] do
        M := HorizontalJoin([ AnnT * tens(e(j), zv) : j in [1..D] ] cat [ AnnT * tens(zv, e(i)) ]);
        for mn in Minors(M, 5) do g := Gcd(g, mn); end for;
        if g eq 1 then break; end if;
    end for;
    if g eq 0 or Degree(g) le 0 then continue; end if;
    for fa in Factorization(g) do
        if Degree(fa[1]) eq 1 then
            tv := -Coefficient(fa[1], 0) / Coefficient(fa[1], 1);
            if tv eq 0 then continue; end if;
            zvec := [ Ft | (j eq k) select 1 else ((j eq l) select tv else 0) : j in [1..D] ];
            nefound := true; nekl := <k, l>; break k;
        end if;
    end for;
end for; end for;
printf "NEGEN %o found=%o k,l=%o z=%o (%.1os)\n", label, nefound, nekl, zvec, Realtime(tNE);
if nefound then
    // new basis y: y_m = x_m (m ne l), y_l = z = x_k + tv x_l  =>  x_l = (y_l - y_k)/tv
    // R in the y-coordinates: substitute x = B y with B the inverse change
    // x_l = (y_l - y_k)/tv, x_m = y_m otherwise: row a of Bm = coefficients of x_a in y
    Bm := IdentityMatrix(Ft, D); Bm[nekl[2], nekl[2]] := 1/zvec[nekl[2]]; Bm[nekl[2], nekl[1]] := -1/zvec[nekl[2]];
    // a relation sum r_ab x_a x_b becomes sum r_ab (sum_p B[a,p] y_p)(sum_q B[b,q] y_q)
    Mg := Mg * KroneckerProduct(Bm, Bm);
end if;
