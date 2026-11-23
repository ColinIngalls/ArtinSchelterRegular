load "SolvePipeline.m";
DoHilbert := true;
D := 4; NR := 16; NRel := 6;
StratumId := 111; Combo := "222"; CompId := 21;
N := 8; E := [3, 7, 7, 1]; P := []; NC := 17;
Words := [[3, 4, 3, 4],[3, 3, 4, 4],[2, 4, 2, 4],[2, 3, 4, 4],[2, 4, 3, 4],[2, 4, 4, 3],[2, 2, 4, 4],[1, 3, 3, 3],[1, 2, 3, 3],[1, 3, 2, 3],[1, 3, 3, 2],[1, 2, 2, 3],[1, 2, 3, 2],[1, 3, 2, 2],[1, 2, 2, 2],[1, 1, 1, 3],[1, 1, 1, 2]];
Entries := [<12,15,1,[0, 0, 0, 0]>,<15,12,1,[0, 0, 0, 1]>,<12,12,2,[0, 0, 0, 0]>,<16,11,2,[0, 0, 0, 1]>,<15,15,2,[0, 0, 0, 2]>,<11,16,2,[0, 0, 1, 2]>,<8,14,3,[0, 0, 0, 0]>,<14,8,3,[0, 0, 0, 1]>,<8,12,4,[0, 0, 0, 0]>,<16,7,4,[0, 0, 0, 1]>,<15,14,4,[0, 0, 0, 2]>,<10,16,4,[0, 0, 1, 2]>,<8,15,5,[0, 0, 0, 0]>,<15,8,5,[0, 0, 0, 1]>,<12,14,5,[0, 0, 1, 1]>,<14,12,5,[0, 0, 1, 2]>,<7,16,6,[0, 0, 0, 0]>,<12,8,6,[0, 0, 1, 0]>,<16,10,6,[0, 0, 1, 1]>,<14,15,6,[0, 0, 1, 2]>,<8,8,7,[0, 0, 0, 0]>,<16,6,7,[0, 0, 0, 1]>,<14,14,7,[0, 0, 0, 2]>,<6,16,7,[0, 1, 0, 2]>,<3,11,8,[0, 0, 0, 0]>,<11,3,8,[0, 0, 1, 0]>,<11,9,8,[0, 0, 2, 0]>,<9,11,8,[0, 0, 3, 0]>,<3,7,9,[0, 0, 0, 0]>,<11,2,9,[0, 0, 1, 0]>,<10,9,9,[0, 0, 2, 0]>,<5,11,9,[0, 1, 2, 0]>,<3,10,10,[0, 0, 0, 0]>,<10,3,10,[0, 0, 1, 0]>,<7,9,10,[0, 1, 1, 0]>,<9,7,10,[0, 1, 2, 0]>,<2,11,11,[0, 0, 0, 0]>,<7,3,11,[0, 1, 0, 0]>,<11,5,11,[0, 1, 1, 0]>,<9,10,11,[0, 1, 2, 0]>,<3,6,12,[0, 0, 0, 0]>,<10,2,12,[0, 0, 1, 0]>,<6,9,12,[0, 1, 1, 0]>,<5,7,12,[0, 2, 1, 0]>,<2,7,13,[0, 0, 0, 0]>,<7,2,13,[0, 1, 0, 0]>,<10,5,13,[0, 1, 1, 0]>,<5,10,13,[0, 2, 1, 0]>,<2,10,14,[0, 0, 0, 0]>,<6,3,14,[0, 1, 0, 0]>,<7,5,14,[0, 2, 0, 0]>,<9,6,14,[0, 2, 1, 0]>,<2,6,15,[0, 0, 0, 0]>,<6,2,15,[0, 1, 0, 0]>,<6,5,15,[0, 2, 0, 0]>,<5,6,15,[0, 3, 0, 0]>,<3,1,16,[0, 0, 0, 0]>,<9,1,16,[0, 0, 1, 0]>,<1,9,16,[1, 0, 1, 0]>,<1,3,16,[2, 0, 1, 0]>,<2,1,17,[0, 0, 0, 0]>,<5,1,17,[0, 1, 0, 0]>,<1,5,17,[1, 1, 0, 0]>,<1,2,17,[2, 1, 0, 0]>];
// rings for stage C (same names as stage B so the printed generators parse)
SetColumns(0);
K<z> := CyclotomicField(N);
m := #P;
if m gt 0 then
    F := RationalFunctionField(K, m);
    AssignNames(~F, [ Sprintf("s%o", j) : j in [1..m] ]);
else
    F := K;
end if;
s1 := m ge 1 select F.1 else F!1; s2 := m ge 2 select F.2 else F!1; s3 := m ge 3 select F.3 else F!1;
R<[c]> := PolynomialRing(F, NC);
Gens := [ R | c[17], c[16], c[13]*c[14]-c[11]*c[15], c[12]*c[14]-c[10]*c[15], c[9]*c[14]-c[8]*c[15], c[12]*c[13]-c[9]*c[15], c[10]*c[13]-c[8]*c[15], c[11]*c[12]-c[8]*c[15], c[10]*c[11]-c[8]*c[14], c[9]*c[11]-c[8]*c[13], c[9]*c[10]-c[8]*c[12], c[7]*c[10]+z^3*c[6]*c[12]-c[4]*c[14]+c[2]*c[15], c[7]*c[8]+z^3*c[6]*c[9]-c[4]*c[11]+c[2]*c[13], c[3]*c[4]-z^3*c[3]*c[6]-2*c[5]*c[7], c[1]*c[4]-2*c[2]*c[5]-z^3*c[1]*c[6], c[2]*c[3]-c[1]*c[7], c[1]*c[3]-c[5]^2+c[4]*c[6]-z*c[2]*c[7], c[7]*c[13]^2-c[4]*c[13]*c[15]+z^3*c[6]*c[13]*c[15]+c[2]*c[15]^2, c[3]*c[13]^2-2*c[5]*c[13]*c[15]+c[1]*c[15]^2, c[7]*c[11]*c[13]-c[4]*c[11]*c[15]+z^3*c[6]*c[11]*c[15]+c[2]*c[14]*c[15], c[3]*c[11]*c[13]-2*c[5]*c[11]*c[15]+c[1]*c[14]*c[15], c[7]*c[9]*c[13]-c[4]*c[9]*c[15]+z^3*c[6]*c[9]*c[15]+c[2]*c[12]*c[15], c[6]*c[9]*c[13]+z*c[4]*c[11]*c[13]-z*c[2]*c[13]^2-z*c[4]*c[8]*c[15]-c[6]*c[8]*c[15]+z*c[2]*c[10]*c[15], c[3]*c[9]*c[13]-2*c[5]*c[9]*c[15]+c[1]*c[12]*c[15], c[3]*c[8]*c[13]-2*c[5]*c[8]*c[15]+c[1]*c[10]*c[15], c[7]*c[11]^2-c[4]*c[11]*c[14]+z^3*c[6]*c[11]*c[14]+c[2]*c[14]^2, c[4]*c[11]^2-z^3*c[6]*c[8]*c[13]-c[2]*c[11]*c[13]-c[4]*c[8]*c[14]+z^3*c[6]*c[8]*c[14]+c[2]*c[10]*c[14], c[3]*c[11]^2-2*c[5]*c[11]*c[14]+c[1]*c[14]^2, c[3]*c[8]*c[11]-2*c[5]*c[8]*c[14]+c[1]*c[10]*c[14], c[7]*c[9]^2-c[4]*c[9]*c[12]+z^3*c[6]*c[9]*c[12]+c[2]*c[12]^2, c[6]*c[9]^2-z*c[4]*c[8]*c[12]-c[6]*c[8]*c[12]+z*c[2]*c[10]*c[12]+z*c[4]*c[8]*c[13]-z*c[2]*c[9]*c[13], c[3]*c[9]^2-2*c[5]*c[9]*c[12]+c[1]*c[12]^2, c[6]*c[8]*c[9]-z*c[4]*c[8]*c[10]-c[6]*c[8]*c[10]+z*c[2]*c[10]^2+z*c[4]*c[8]*c[11]-z*c[2]*c[8]*c[13], c[3]*c[8]*c[9]-2*c[5]*c[8]*c[12]+c[1]*c[10]*c[12], c[3]*c[8]^2-2*c[5]*c[8]*c[10]+c[1]*c[10]^2, c[4]*c[5]^2-c[4]^2*c[6]-z^3*c[5]^2*c[6]+z^3*c[4]*c[6]^2+z*c[2]*c[4]*c[7]-2*c[1]*c[5]*c[7]+c[2]*c[6]*c[7], c[2]*c[5]^2-c[2]*c[4]*c[6]-c[1]^2*c[7]+z*c[2]^2*c[7], c[4]*c[8]*c[10]*c[14]-z^3*c[6]*c[8]*c[10]*c[14]-c[2]*c[10]^2*c[14]-c[4]*c[8]*c[11]*c[14]+z^3*c[6]*c[8]^2*c[15]+c[2]*c[8]*c[11]*c[15], c[5]^2*c[13]^2-c[4]*c[6]*c[13]^2+z*c[2]*c[4]*c[13]*c[15]-2*c[1]*c[5]*c[13]*c[15]+c[2]*c[6]*c[13]*c[15]+c[1]^2*c[15]^2-z*c[2]^2*c[15]^2, c[5]^2*c[11]*c[13]-c[4]*c[6]*c[11]*c[13]+z*c[2]*c[4]*c[11]*c[15]-2*c[1]*c[5]*c[11]*c[15]+c[2]*c[6]*c[11]*c[15]+c[1]^2*c[14]*c[15]-z*c[2]^2*c[14]*c[15], c[5]^2*c[9]*c[13]+z*c[4]^2*c[11]*c[13]-z*c[2]*c[4]*c[13]^2-z*c[4]^2*c[8]*c[15]-c[4]*c[6]*c[8]*c[15]+z*c[2]*c[4]*c[9]*c[15]-2*c[1]*c[5]*c[9]*c[15]+c[2]*c[6]*c[9]*c[15]+z*c[2]*c[4]*c[10]*c[15]+c[1]^2*c[12]*c[15]-z*c[2]^2*c[12]*c[15], c[5]^2*c[8]*c[13]-c[4]*c[6]*c[8]*c[13]+z*c[2]*c[4]*c[8]*c[15]-2*c[1]*c[5]*c[8]*c[15]+c[2]*c[6]*c[8]*c[15]+c[1]^2*c[10]*c[15]-z*c[2]^2*c[10]*c[15], c[5]^2*c[11]^2-z^3*c[6]^2*c[8]*c[13]-c[2]*c[6]*c[11]*c[13]-c[4]*c[6]*c[8]*c[14]+z^3*c[6]^2*c[8]*c[14]+c[2]*c[6]*c[10]*c[14]+z*c[2]*c[4]*c[11]*c[14]-2*c[1]*c[5]*c[11]*c[14]+c[2]*c[6]*c[11]*c[14]+c[1]^2*c[14]^2-z*c[2]^2*c[14]^2, c[2]*c[5]*c[11]^2+(1/2)*z^3*c[1]*c[6]*c[11]^2-(1/2)*z^3*c[1]*c[6]*c[8]*c[13]-(1/2)*c[1]*c[2]*c[11]*c[13]-c[2]*c[5]*c[8]*c[14]+(1/2)*c[1]*c[2]*c[10]*c[14], c[5]^2*c[8]*c[11]-c[4]*c[6]*c[8]*c[11]+z*c[2]*c[4]*c[8]*c[14]-2*c[1]*c[5]*c[8]*c[14]+c[2]*c[6]*c[8]*c[14]+c[1]^2*c[10]*c[14]-z*c[2]^2*c[10]*c[14], c[4]*c[8]*c[10]^2-z^3*c[6]*c[8]*c[10]^2-c[2]*c[10]^3+z^3*c[6]*c[8]^2*c[12]-c[4]*c[8]^2*c[14]+c[2]*c[8]^2*c[15], c[5]^2*c[9]^2-z*c[4]^2*c[8]*c[12]-c[4]*c[6]*c[8]*c[12]+z*c[2]*c[4]*c[9]*c[12]-2*c[1]*c[5]*c[9]*c[12]+c[2]*c[6]*c[9]*c[12]+z*c[2]*c[4]*c[10]*c[12]+c[1]^2*c[12]^2-z*c[2]^2*c[12]^2+z*c[4]^2*c[8]*c[13]-z*c[2]*c[4]*c[9]*c[13], c[5]^2*c[8]*c[9]-z*c[4]^2*c[8]*c[10]-c[4]*c[6]*c[8]*c[10]+z*c[2]*c[4]*c[10]^2+z*c[4]^2*c[8]*c[11]+z*c[2]*c[4]*c[8]*c[12]-2*c[1]*c[5]*c[8]*c[12]+c[2]*c[6]*c[8]*c[12]+c[1]^2*c[10]*c[12]-z*c[2]^2*c[10]*c[12]-z*c[2]*c[4]*c[8]*c[13], c[5]^2*c[8]^2-c[4]*c[6]*c[8]^2+z*c[2]*c[4]*c[8]*c[10]-2*c[1]*c[5]*c[8]*c[10]+c[2]*c[6]*c[8]*c[10]+c[1]^2*c[10]^2-z*c[2]^2*c[10]^2, c[2]*c[5]*c[8]*c[10]*c[14]-(1/2)*c[1]*c[2]*c[10]^2*c[14]-c[2]*c[5]*c[8]*c[11]*c[14]-(1/2)*z^3*c[1]*c[6]*c[8]*c[11]*c[14]+(1/2)*z^3*c[1]*c[6]*c[8]^2*c[15]+(1/2)*c[1]*c[2]*c[8]*c[11]*c[15], c[1]*c[5]*c[6]*c[11]^2-c[1]*c[5]*c[6]*c[8]*c[13]+2*c[2]*c[6]^2*c[8]*c[13]+z*c[1]*c[2]*c[5]*c[11]*c[13]-2*z*c[2]^2*c[6]*c[11]*c[13]-2*c[2]*c[6]^2*c[8]*c[14]-z*c[1]*c[2]*c[5]*c[10]*c[14]+2*z*c[2]^2*c[6]*c[10]*c[14]-2*c[1]^2*c[6]*c[11]*c[14]+2*z*c[2]^2*c[6]*c[11]*c[14]+2*z*c[1]^2*c[2]*c[14]^2-2*z^2*c[2]^3*c[14]^2+2*c[1]^2*c[6]*c[8]*c[15]-2*z*c[2]^2*c[6]*c[8]*c[15]-2*z*c[1]^2*c[2]*c[11]*c[15]+2*z^2*c[2]^3*c[11]*c[15], c[2]*c[5]*c[8]*c[10]^2-(1/2)*c[1]*c[2]*c[10]^3+(1/2)*z^3*c[1]*c[6]*c[8]^2*c[12]-c[2]*c[5]*c[8]^2*c[14]-(1/2)*z^3*c[1]*c[6]*c[8]^2*c[14]+(1/2)*c[1]*c[2]*c[8]^2*c[15], c[2]*c[6]^2*c[8]*c[10]*c[14]+(1/2)*z*c[1]*c[2]*c[5]*c[10]^2*c[14]-z*c[2]^2*c[6]*c[10]^2*c[14]-(1/2)*c[1]*c[5]*c[6]*c[8]*c[11]*c[14]+c[1]^2*c[6]*c[8]*c[14]^2-z*c[2]^2*c[6]*c[8]*c[14]^2-z*c[1]^2*c[2]*c[10]*c[14]^2+z^2*c[2]^3*c[10]*c[14]^2+(1/2)*c[1]*c[5]*c[6]*c[8]^2*c[15]-c[2]*c[6]^2*c[8]^2*c[15]-c[1]^2*c[6]*c[8]*c[10]*c[15]+z*c[2]^2*c[6]*c[8]*c[10]*c[15]-(1/2)*z*c[1]*c[2]*c[5]*c[8]*c[11]*c[15]+z*c[2]^2*c[6]*c[8]*c[11]*c[15]+z*c[1]^2*c[2]*c[8]*c[14]*c[15]-z^2*c[2]^3*c[8]*c[14]*c[15], c[1]^2*c[6]^2*c[11]^2-2*z*c[1]*c[2]*c[5]*c[6]*c[8]*c[13]-c[1]^2*c[6]^2*c[8]*c[13]+4*z*c[2]^2*c[6]^2*c[8]*c[13]+2*z^2*c[1]*c[2]^2*c[5]*c[11]*c[13]+z*c[1]^2*c[2]*c[6]*c[11]*c[13]-4*z^2*c[2]^3*c[6]*c[11]*c[13]+2*z*c[1]*c[2]*c[5]*c[6]*c[8]*c[14]-4*z*c[2]^2*c[6]^2*c[8]*c[14]-2*z^2*c[1]*c[2]^2*c[5]*c[10]*c[14]-z*c[1]^2*c[2]*c[6]*c[10]*c[14]+4*z^2*c[2]^3*c[6]*c[10]*c[14]-4*z*c[1]^2*c[2]*c[6]*c[11]*c[14]+4*z^2*c[2]^3*c[6]*c[11]*c[14]+4*z^2*c[1]^2*c[2]^2*c[14]^2-4*z^3*c[2]^4*c[14]^2+4*z*c[1]^2*c[2]*c[6]*c[8]*c[15]-4*z^2*c[2]^3*c[6]*c[8]*c[15]-4*z^2*c[1]^2*c[2]^2*c[11]*c[15]+4*z^3*c[2]^4*c[11]*c[15], c[2]*c[6]^2*c[8]*c[10]^2+(1/2)*z*c[1]*c[2]*c[5]*c[10]^3-z*c[2]^2*c[6]*c[10]^3+(1/2)*c[1]*c[5]*c[6]*c[8]^2*c[12]-c[2]*c[6]^2*c[8]^2*c[12]-c[1]^2*c[6]*c[8]*c[10]*c[12]+z*c[2]^2*c[6]*c[8]*c[10]*c[12]-(1/2)*c[1]*c[5]*c[6]*c[8]^2*c[14]+c[1]^2*c[6]*c[8]*c[10]*c[14]-z*c[2]^2*c[6]*c[8]*c[10]*c[14]-z*c[1]^2*c[2]*c[10]^2*c[14]+z^2*c[2]^3*c[10]^2*c[14]-(1/2)*z*c[1]*c[2]*c[5]*c[8]^2*c[15]+z*c[2]^2*c[6]*c[8]^2*c[15]+z*c[1]^2*c[2]*c[8]*c[10]*c[15]-z^2*c[2]^3*c[8]*c[10]*c[15] ];
label := "st111_222_21"; PTMAXDEG := 30; NTRIES := 300; PTMINE := 2; PTMAXE := 10; PSEED := 5;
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
