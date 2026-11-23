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
        if QuotientDimension(P) ne 1 then continue; end if;
        G := GroebnerBasis(P);
        pt := [ F | 0 : k in [1..NC] ];
        for k in [1..NC] do NF := NormalForm(c[k], P); assert Degree(NF) le 0; pt[k] := MonomialCoefficient(NF, R!1); end for;
        ok0 := forall{ g : g in Gens | Evaluate(g, pt) eq 0 };
        rk := Rank(Matrix(F, #Gens, NC, [ [ Evaluate(Jac[i, k], pt) : k in [1..NC] ] : i in [1..#Gens] ]));
        nz := forall{ k : k in nonz | pt[k] ne 0 };
        printf "PTCAND %o try=%o fix=%o fibre_deg=%o vanish=%o jacrank=%o/%o nonzero=%o\n", label, tr, [ <S[i], vals[i]> : i in [1..#S] ], qd, ok0, rk, codim, nz;
        if ok0 and rk eq codim and nz then
            found +:= 1;
            printf "PTFOUND %o %o\n", label, Sprint(pt);
            if found ge 2 then break tr; end if;
        end if;
    end for;
end for;
printf "PTDONE %o found=%o min_fibre_deg=%o (%.1os)\n", label, found, bestdeg, Realtime(t0);
quit;
