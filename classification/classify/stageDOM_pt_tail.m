// ---- stage DOM_pt tail (2026-11-22, v29 review item 1): DOMAIN certificate at a given point (NEVALS, as in
// stageNE_pt_tail.m).  Search weight vectors lam in [0..LMAX]^D; In = lowest-lam-weight parts of R_p (InitialSpace of
// stageR_tail.m).  If In passes OreTest for some variable (A or A^op), the algebra B = T(V)/(In) is an Ore extension
// B'[x_i; sigma, delta] of a certified regular algebra B' of dimension 3 (a noetherian domain by ATV90 Sect. 8 and
// ATV91 Thm 3.9), so B is a noetherian domain with H_B = (1-t)^-4.  Lowest lam-weight parts = top parts for the
// N-valued weight (LMAX,..,LMAX) - lam, so gr A_p (ascending N-filtration) is a quotient of B with the same Hilbert
// series (A_p is regular), i.e. gr A_p = B, and A_p is a noetherian domain.
// (Header of the NE tail kept below for the point specialisation.)
// ---- stage NE tail: degree-1 NORMAL ELEMENT certificate.  Appended after stageK_tail.m and stageR_tail.m (their
// final quit; removed), so Mg, Ft, D, NRel, label, kverdict, InitialSpace, OreTest, CertReg, LamMax are available.
//
// Claim: let A = T(V)/(R) with H_{A^!} = (1+t)^D and A^! Frobenius at the generic point (the stage-K checks).  If at
// ONE point p of the family some z in V is normal in A_p (z V = V z in A_p,2) and, in a basis y_1..y_{D-1}, y_D = z,
// the torus degeneration with weight 1 on z, 0 on the y_a (lowest-weight parts, InitialSpace(R_p, D, [0,..,0,1])),
//   in_lam(R_p) = R_B + span{ z y_a - tau(y_a) z },   R_B = image of R_p in V'(x)V' (B = A_p/(z)),
// passes the Ore test for y_D (B regular of dim D-1, by ATV in dim 3, and tau an automorphism of B), then
// in_lam(R_p) = relations of B[z; tau], AS-regular, hence Koszul with H^! = (1+t)^D; by the Test D lemma
// (semicontinuity along the torus orbit closure) A_p is Koszul, and then the generic A is Koszul (semicontinuity
// again, H_{A^!} = (1+t)^D generically); with A^! Frobenius (Smith) the generic A is AS-regular.  No separate
// check that z is a non-zero-divisor is needed.
// The point p: every level of Ft = ...(K(s))(t) specialised at random integers (NESEED, NERANGE), as in
// stageKSp_tail.m.  Normal elements at p: the 5x5 minors of [pi(x_j z) (j = 1..D); pi(z x_i)] (pi: V(x)V -> V(x)V/R_p)
// for each i, a homogeneous ideal in the coordinates a of z; its prime components; each LINEAR component is sampled
// at random K-points (NETRIES), non-linear ones are reported (NE_NONRATIONAL, would need a field extension).
if not assigned NESEED then NESEED := 1; end if;
if not assigned NERANGE then NERANGE := 50; end if;
if not assigned NETRIES then NETRIES := 3; end if;
tN := Realtime();
SetSeed(NESEED);
w2 := func< a, b | (a-1)*D + b >;
function NESpecVals(L)
    vs := [* *];
    while Type(L) eq FldFunRat do
        Append(~vs, [ BaseRing(L)!Random([1..NERANGE]) : j in [1..Rank(L)] ]);
        L := BaseRing(L);
    end while;
    return vs, L;
end function;
if assigned NEVALS then                                  // stageNE_pt: the given point (list per level of the tower)
    nevals := [* *]; KK := Ft; lev := 1;
    while Type(KK) eq FldFunRat do
        Append(~nevals, [ BaseRing(KK)!x : x in NEVALS[lev] ]); KK := BaseRing(KK); lev +:= 1;
    end while;
else
    nevals, KK := NESpecVals(Ft);
end if;
function NESpec(x)
    lev := 1;
    while Type(Parent(x)) eq FldFunRat do
        d := Evaluate(Denominator(x), nevals[lev]);
        error if d eq 0, "NE: specialisation hits a denominator (change NESEED)";
        x := Evaluate(Numerator(x), nevals[lev]) / d;
        lev +:= 1;
    end while;
    return KK!x;
end function;
neverdict := "NE_FAIL"; newhy := [];
if not (Type(KK) in {FldRat, FldNum, FldCyc, FldQuad}) then
    neverdict := "NE_SKIP"; Append(~newhy, Sprintf("field_type_%o", Type(KK)));
else
    RbN := EchelonForm(Mg);
    RbN := Submatrix(RbN, 1, 1, NRel, D^2);
    Rp := Matrix(KK, NRel, D^2, [ [ NESpec(RbN[i, j]) : j in [1..D^2] ] : i in [1..NRel] ]);
    assert Rank(Rp) eq NRel;
    if not assigned LMAX then LMAX := 3; end if;
    domok := false; domwhy := "";
    for v in CartesianPower([0..LMAX], D) do
        lam := [ v[i] : i in [1..D] ];
        In := InitialSpace(Rp, D, lam);
        if Nrows(In) ne NRel then continue; end if;
        for i in [1..D] do
            ok, why := OreTest(In, D, i, LamMax);
            if ok then domok := true; domwhy := Sprintf("lam=%o x%o A %o", lam, i, why); break v; end if;
            swap := [ ((j-1) mod D) * D + (j-1) div D + 1 : j in [1..D^2] ];
            Inop := Matrix(KK, Nrows(In), D^2, [ [ In[r, swap[j]] : j in [1..D^2] ] : r in [1..Nrows(In)] ]);
            ok, why := OreTest(Inop, D, i, LamMax);
            if ok then domok := true; domwhy := Sprintf("lam=%o x%o A^op %o", lam, i, why); break v; end if;
        end for;
    end for;
    printf "DOM %o point %o\n", label, Join([ Sprint(v) : v in &cat[ [ x : x in vv ] : vv in nevals ] ], ",");
    printf "DOMVERDICT %o %o %o (%.1os)\n", label, domok select "NOETHERIAN_DOMAIN_BY_ORE_DEGENERATION" else "DOM_FAIL", domwhy, Realtime(tN);
end if;
quit;
