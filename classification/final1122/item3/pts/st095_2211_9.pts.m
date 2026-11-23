load "SolvePipeline.m";
DoHilbert := true;
D := 4; NR := 16; NRel := 6;
StratumId := 95; Combo := "2211"; CompId := 9;
N := 16; E := [5, 13, 13, 1]; P := []; NC := 15;
Words := [[3, 4, 4, 4],[2, 4, 4, 4],[1, 3, 3, 4],[1, 3, 4, 3],[1, 4, 3, 3],[1, 2, 3, 4],[1, 2, 4, 3],[1, 3, 2, 4],[1, 3, 4, 2],[1, 4, 2, 3],[1, 4, 3, 2],[1, 2, 2, 4],[1, 2, 4, 2],[1, 4, 2, 2],[1, 1, 1, 4]];
Entries := [<12,16,1,[0, 0, 0, 0]>,<16,12,1,[0, 0, 0, 1]>,<16,15,1,[0, 0, 0, 2]>,<15,16,1,[0, 0, 0, 3]>,<8,16,2,[0, 0, 0, 0]>,<16,8,2,[0, 0, 0, 1]>,<16,14,2,[0, 0, 0, 2]>,<14,16,2,[0, 0, 0, 3]>,<4,11,3,[0, 0, 0, 0]>,<15,3,3,[0, 0, 0, 1]>,<11,13,3,[0, 0, 1, 1]>,<9,12,3,[0, 0, 2, 1]>,<3,12,4,[0, 0, 0, 0]>,<12,3,4,[0, 0, 1, 0]>,<15,9,4,[0, 0, 1, 1]>,<9,15,4,[0, 0, 2, 1]>,<3,15,5,[0, 0, 0, 0]>,<11,4,5,[0, 0, 1, 0]>,<12,9,5,[0, 0, 2, 0]>,<13,11,5,[0, 0, 2, 1]>,<4,7,6,[0, 0, 0, 0]>,<15,2,6,[0, 0, 0, 1]>,<10,13,6,[0, 0, 1, 1]>,<5,12,6,[0, 1, 1, 1]>,<3,8,7,[0, 0, 0, 0]>,<12,2,7,[0, 0, 1, 0]>,<14,9,7,[0, 0, 1, 1]>,<5,15,7,[0, 1, 1, 1]>,<4,10,8,[0, 0, 0, 0]>,<14,3,8,[0, 0, 0, 1]>,<7,13,8,[0, 1, 0, 1]>,<9,8,8,[0, 1, 1, 1]>,<2,12,9,[0, 0, 0, 0]>,<8,3,9,[0, 1, 0, 0]>,<15,5,9,[0, 1, 0, 1]>,<9,14,9,[0, 1, 1, 1]>,<3,14,10,[0, 0, 0, 0]>,<10,4,10,[0, 0, 1, 0]>,<8,9,10,[0, 1, 1, 0]>,<13,7,10,[0, 1, 1, 1]>,<2,15,11,[0, 0, 0, 0]>,<7,4,11,[0, 1, 0, 0]>,<12,5,11,[0, 1, 1, 0]>,<13,10,11,[0, 1, 1, 1]>,<4,6,12,[0, 0, 0, 0]>,<14,2,12,[0, 0, 0, 1]>,<6,13,12,[0, 1, 0, 1]>,<5,8,12,[0, 2, 0, 1]>,<2,8,13,[0, 0, 0, 0]>,<8,2,13,[0, 1, 0, 0]>,<14,5,13,[0, 1, 0, 1]>,<5,14,13,[0, 2, 0, 1]>,<2,14,14,[0, 0, 0, 0]>,<6,4,14,[0, 1, 0, 0]>,<8,5,14,[0, 2, 0, 0]>,<13,6,14,[0, 2, 0, 1]>,<4,1,15,[0, 0, 0, 0]>,<13,1,15,[0, 0, 0, 1]>,<1,13,15,[1, 0, 0, 1]>,<1,4,15,[2, 0, 0, 1]>];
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
Gens := [ R | c[15], c[10]*c[13]+c[11]*c[13]-c[7]*c[14]-c[9]*c[14], c[5]*c[13]-c[4]*c[14], c[11]*c[12]-c[8]*c[14], c[10]*c[12]-c[6]*c[14], c[9]*c[12]-c[6]*c[13]-z^7*c[7]*c[13]+z^7*c[9]*c[13]-z^6*c[11]*c[13]-z^7*c[6]*c[14]+z^6*c[7]*c[14]+z^7*c[8]*c[14], c[7]*c[12]+z^7*c[7]*c[13]-c[8]*c[13]-z^7*c[9]*c[13]+z^6*c[11]*c[13]+z^7*c[6]*c[14]-z^6*c[7]*c[14]-z^7*c[8]*c[14], c[5]*c[12]-c[3]*c[14], c[4]*c[12]-c[3]*c[13], c[9]*c[10]-z*c[6]*c[11]+c[7]*c[11]+z^7*c[10]*c[11]+z*c[3]*c[14]-2*c[4]*c[14]-z^7*c[5]*c[14], c[8]*c[10]-c[6]*c[11], c[8]*c[9]+z^7*c[9]^2+z^7*c[8]*c[11]-z^6*c[9]*c[11]-c[3]*c[13]-z^7*c[4]*c[13]-z^7*c[3]*c[14]+z^6*c[4]*c[14], c[7]*c[9]-c[6]*c[11]-c[4]*c[13]+c[3]*c[14], c[6]*c[8]+z^7*c[7]*c[8]+z^7*c[6]*c[9]-z^6*c[6]*c[11]-c[3]*c[12]-2*z^7*c[3]*c[13]+z^6*c[3]*c[14], c[5]*c[8]-c[3]*c[11], c[2]*c[8]+z^7*c[2]*c[9]-c[1]*c[12]-z^7*c[1]*c[13], c[6]*c[7]+z^7*c[7]^2+z^7*c[6]*c[10]-z^6*c[7]*c[10]-c[3]*c[13]-z^7*c[4]*c[13]-z^7*c[3]*c[14]+z^6*c[4]*c[14], c[5]*c[7]+c[5]*c[9]-c[4]*c[10]-c[4]*c[11], c[3]*c[7]+z^7*c[4]*c[7]-c[4]*c[8]-z^7*c[4]*c[9]+z^6*c[5]*c[9]+z^7*c[3]*c[10]-z^6*c[4]*c[10]-z^7*c[3]*c[11], c[2]*c[7]+z^7*c[2]*c[10]-c[1]*c[13]-z^7*c[1]*c[14], c[5]*c[6]-c[3]*c[10], c[4]*c[6]+z^7*c[4]*c[7]-c[3]*c[9]-z^7*c[4]*c[9]+z^6*c[5]*c[9]+z^7*c[3]*c[10]-z^6*c[4]*c[10]-z^7*c[3]*c[11], c[2]*c[4]+z^7*c[2]*c[5]-c[1]*c[9]-z^7*c[1]*c[11], c[2]*c[3]+z^6*c[2]*c[5]-c[1]*c[6]-z^7*c[1]*c[7]+z^7*c[1]*c[9]-z^6*c[1]*c[11], c[7]*c[11]*c[13]+z*c[8]*c[11]*c[13]-c[9]*c[11]*c[13]-z^7*c[11]^2*c[13]-z*c[7]*c[8]*c[14]+c[6]*c[11]*c[14]+z^7*c[7]*c[11]*c[14]-c[8]*c[11]*c[14], c[6]*c[11]*c[13]+c[8]*c[11]*c[13]-c[7]*c[8]*c[14]+z^7*c[9]^2*c[14]+z^7*c[8]*c[11]*c[14]-z^6*c[9]*c[11]*c[14]-c[3]*c[13]*c[14]-z^7*c[4]*c[13]*c[14]-z^7*c[3]*c[14]^2+z^6*c[4]*c[14]^2, c[3]*c[11]*c[13]-c[4]*c[8]*c[14], c[5]*c[9]^2-z*c[3]*c[9]*c[11]+z^7*c[5]*c[9]*c[11]+c[3]*c[11]^2+z*c[3]*c[4]*c[14]-c[4]^2*c[14]-c[3]*c[5]*c[14]-z^7*c[4]*c[5]*c[14], c[3]*c[5]*c[9]+2*z^7*c[4]*c[5]*c[9]-z^6*c[5]^2*c[9]-c[3]*c[4]*c[10]-z^7*c[4]^2*c[10]-z^7*c[3]*c[5]*c[10]+z^6*c[4]*c[5]*c[10]-z^7*c[4]^2*c[11]+z^7*c[3]*c[5]*c[11], c[2]*c[5]*c[9]+z^7*c[2]*c[5]*c[11]-z*c[1]*c[6]*c[11]+c[1]*c[7]*c[11]-c[1]*c[9]*c[11]-z^7*c[1]*c[11]^2+z*c[1]*c[3]*c[14]-c[1]*c[4]*c[14], c[2]^2*c[5]-c[1]*c[2]*c[10]-c[1]*c[2]*c[11]+c[1]^2*c[14], c[3]*c[4]*c[10]^2+z^7*c[4]^2*c[10]^2+z^7*c[3]*c[5]*c[10]^2-z^6*c[4]*c[5]*c[10]^2-z*c[3]^2*c[10]*c[11]+2*c[3]*c[4]*c[10]*c[11]+2*z^7*c[4]^2*c[10]*c[11]-2*z^6*c[4]*c[5]*c[10]*c[11]+z^5*c[5]^2*c[10]*c[11]+c[3]*c[4]*c[11]^2+z^7*c[4]^2*c[11]^2+z^7*c[3]*c[5]*c[11]^2-z^6*c[4]*c[5]*c[11]^2+z*c[3]^2*c[5]*c[14]-4*c[3]*c[4]*c[5]*c[14]-4*z^7*c[4]^2*c[5]*c[14]-2*z^7*c[3]*c[5]^2*c[14]+4*z^6*c[4]*c[5]^2*c[14]-z^5*c[5]^3*c[14] ];
label := "st095_2211_9"; PTMAXDEG := 24; NTRIES := 300;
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
