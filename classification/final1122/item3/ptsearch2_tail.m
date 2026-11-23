// final1122 item 3(a): exact K-rational (or low-degree) smooth points on the prime Q (stage-C header + Gens above).
// Fix a random set of dimQ coordinates to small nonzero integers (one of them plays the projective normalisation);
// if the fibre is 0-dimensional, decompose it over K and keep components that are K-points.  Certificate: all Gens
// vanish, Jacobian rank = NC - dimQ (smooth point of V(Q)), coordinates not in Q are nonzero.
if not assigned NTRIES then NTRIES := 400; end if;
if not assigned PSEED then PSEED := 1; end if;
SetSeed(PSEED);
Q := ideal< R | Gens >;
dimQ := Dimension(Q);
zeroc := [ k : k in [1..NC] | c[k] in Q ];
nonz := [ k : k in [1..NC] | not k in zeroc ];
codim := NC - dimQ;
Jac := Matrix(R, #Gens, NC, [ [ Derivative(g, c[k]) : k in [1..NC] ] : g in Gens ]);
printf "PTS %o dimQ=%o codim=%o zero=%o\n", label, dimQ, codim, zeroc;
found := 0; t0 := Realtime(); bestdeg := 10^6;
for tr in [1..NTRIES] do
    S := []; pool := nonz;
    while #S lt dimQ do k := Random(pool); Append(~S, k); Exclude(~pool, k); end while;
    vals := [ Random([1..9]) * (-1)^Random([0,1]) : k in S ];
    I0 := Q + ideal< R | [ c[S[i]] - vals[i] : i in [1..#S] ] >;
    if Dimension(I0) ne 0 then continue; end if;
    qd := QuotientDimension(I0);
    if qd lt bestdeg then bestdeg := qd; end if;
    if qd gt PTMAXDEG then continue; end if;
    for P in RadicalDecomposition(I0) do
        e := QuotientDimension(P);
        if e lt PTMINE or e gt PTMAXE then continue; end if;
        // shape lemma: lex GB { f(c_l), c_k - g_k(c_l) } for some live coordinate c_l
        // lex order with a coordinate that is nonzero on V(Q) and not fixed as the LAST variable (shape lemma)
        lvc := [ k : k in nonz | not k in S ]; lv0 := lvc[#lvc];
        ord := [ k : k in [1..NC] | k ne lv0 ] cat [ lv0 ];          // Rl.j <-> c[ord[j]]
        Rl := PolynomialRing(F, NC, "lex");
        toRl := hom< R -> Rl | [ Rl.Position(ord, i) : i in [1..NC] ] >;
        Pl := ideal< Rl | [ toRl(g) : g in Basis(P) ] >;
        Gl := GroebnerBasis(Pl);
        f := Gl[#Gl];
        if not (IsUnivariate(f) and Degree(f) eq e and #Gl eq NC) then continue; end if;
        uf := UnivariatePolynomial(f);
        if not IsIrreducible(uf) then continue; end if;
        L := e eq 1 select F else ext< F | uf >;
        rt := e eq 1 select Roots(uf)[1][1] else L.1;
        pt := [ L | 0 : k in [1..NC] ];
        lv := [ k : k in [1..NC] | Degree(f, k) gt 0 ][1];
        pt[ord[lv]] := rt;
        okshape := true;
        for g in Gl[1..#Gl-1] do
            ks := [ k : k in [1..NC] | k ne lv and Degree(g, k) gt 0 ];
            if #ks ne 1 or Degree(g, ks[1]) ne 1 then okshape := false; break; end if;
            k := ks[1]; lc := MonomialCoefficient(g, Rl.k);
            pt[ord[k]] := -Evaluate(UnivariatePolynomial(g - lc*Rl.k), rt) / lc;
        end for;
        if not okshape then continue; end if;
        ok0 := forall{ g : g in Gens | Evaluate(g, pt) eq 0 };
        rk := Rank(Matrix(L, #Gens, NC, [ [ Evaluate(Jac[i, k], pt) : k in [1..NC] ] : i in [1..#Gens] ]));
        nz := forall{ k : k in nonz | pt[k] ne 0 };
        printf "PTCAND %o try=%o fix=%o fibre_deg=%o ext_deg=%o vanish=%o jacrank=%o/%o nonzero=%o\n", label, tr, [ <S[i], vals[i]> : i in [1..#S] ], qd, e, ok0, rk, codim, nz;
        if ok0 and rk eq codim and nz then
            found +:= 1;
            printf "PTFOUND %o ext=%o point=%o\n", label, Sprint(uf), Sprint([ Eltseq(L!x) : x in pt ]);
            if found ge 2 then break tr; end if;
        end if;
    end for;
end for;
printf "PTDONE %o found=%o min_fibre_deg=%o (%.1os)\n", label, found, bestdeg, Realtime(t0);
quit;
