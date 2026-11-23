// ---- stage NE_pt tail (2026-11-22, copy of stageNE_tail.m with NEVALS = a given point, e.g. a Section 13 witness point):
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
    Kq := KernelMatrix(Transpose(Rp));                   // rows w with Rp w^T = 0: pi(v) = v Kq^T
    nq := Nrows(Kq);
    PA := PolynomialRing(KK, D, "grevlex");
    // row vector of v(x)V(x)... in V(x)V as polynomials in a, then pi
    function PiRow(cfs)                                  // cfs: sequence of D^2 linear forms in PA
        return [ &+[ PA | cfs[j] * Kq[q, j] : j in [1..D^2] ] : q in [1..nq] ];
    end function;
    rowsVz := [];                                        // pi(x_j z), z = sum a_k x_k
    for j in [1..D] do
        cf := [ PA!0 : t in [1..D^2] ];
        for k in [1..D] do cf[w2(j, k)] +:= PA.k; end for;
        Append(~rowsVz, PiRow(cf));
    end for;
    gens := [];
    for i in [1..D] do
        cf := [ PA!0 : t in [1..D^2] ];
        for k in [1..D] do cf[w2(k, i)] +:= PA.k; end for;
        Mi := Matrix(PA, D+1, nq, rowsVz cat [ PiRow(cf) ]);
        gens cat:= Minors(Mi, D+1);
    end for;
    INE := ideal< PA | [ g : g in gens | g ne 0 ] >;
    printf "NE %o point %o; normal-element ideal: %o generators (%.1os)\n", label, Join([ Sprint(v) : v in &cat[ [ x : x in vv ] : vv in nevals ] ], ","), #Basis(INE), Realtime(tN);
    comps := (INE eq ideal< PA | 0 >) select [ INE ] else RadicalDecomposition(INE);
    comps := [ P : P in comps | Dimension(P) ge 1 ];    // projective points: affine dim >= 1
    printf "NE %o components (projdim:GB degrees): %o\n", label, Join([ Sprintf("%o:%o", Dimension(P) - 1, Join([ Sprint(TotalDegree(g)) : g in GroebnerBasis(P) ], ",")) : P in comps ], " ");
    found := false;
    for P in comps do
        GB := GroebnerBasis(P);
        if not forall{g : g in GB | TotalDegree(g) eq 1} then
            if Dimension(P) ne 1 then Append(~newhy, Sprintf("NE_NONRATIONAL(projdim %o)", Dimension(P) - 1)); continue; end if;
            // a projective point over an extension: chart PA.k = 1, adjoin the root, test there
            kc := [ k : k in [1..D] | not PA.k in P ][1];
            PAl := ChangeOrder(PA, "lex");
            Paff := ideal< PAl | [ PAl!g : g in GB ] cat [ PAl.kc - 1 ] >;
            GBl := GroebnerBasis(Paff);
            uni := [ g : g in GBl | #{ i : i in [1..D] | Degree(g, i) gt 0 } eq 1 ];
            f := UnivariatePolynomial(uni[#uni]);
            KE := Degree(f) eq 1 select KK else ext< KK | f >;
            VE := Variety(ChangeRing(Paff, KE));
            if #VE eq 0 then Append(~newhy, "NE_NONRATIONAL(no point over the extension)"); continue; end if;
            aE := Vector(KE, [ VE[1][k] : k in [1..D] ]);
            RpE := ChangeRing(Rp, KE);
            kk := [ k : k in [1..D] | aE[k] ne 0 ][1];
            Pm := Matrix(KE, D, D, [ [ (k eq j) select KE!1 else KE!0 : k in [1..D] ] : j in [1..D] | j ne kk ] cat [ Eltseq(aE) ]);
            Q := Pm^-1;
            Rnew := Matrix(KE, NRel, D^2, [ Eltseq(Transpose(Q) * Matrix(KE, D, D, [ RpE[r, j] : j in [1..D^2] ]) * Q) : r in [1..NRel] ]);
            In := InitialSpace(Rnew, D, [ 0 : j in [1..D-1] ] cat [ 1 ]);
            ok, why := OreTest(In, D, D, LamMax);
            if not ok then
                swap := [ ((j-1) mod D) * D + (j-1) div D + 1 : j in [1..D^2] ];
                Inop := Matrix(KE, Nrows(In), D^2, [ [ In[r, swap[j]] : j in [1..D^2] ] : r in [1..Nrows(In)] ]);
                ok, why2 := OreTest(Inop, D, D, LamMax);
                why := why cat " op:" cat why2;
            end if;
            Append(~newhy, Sprintf("z(deg %o ext)=[%o] %o", Degree(KE, KK), Join([ Sprint(c) : c in Eltseq(aE) ], ","), why));
            if ok then found := true; break P; end if;
            continue;
        end if;
        Lin := Matrix(KK, #GB, D, [ [ MonomialCoefficient(g, PA.k) : k in [1..D] ] : g in GB ]);
        Ker := KernelMatrix(Transpose(Lin));             // rows: basis of the linear space of z's
        for tr in [1..NETRIES] do
            cr := [ Random([-NERANGE..NERANGE]) : r in [1..Nrows(Ker)] ];   // one coefficient per kernel vector
            a := Vector(KK, [ &+[ KK | cr[r] * Ker[r, k] : r in [1..Nrows(Ker)] ] : k in [1..D] ]);
            if IsZero(a) then continue; end if;
            // check normality of z directly: pi(z V) in pi(V z)
            Mzz := Matrix(KK, D, nq, [ [ Evaluate(x, Eltseq(a)) : x in r ] : r in rowsVz ]);
            Mzv := Matrix(KK, D, nq, [ [ &+[ KK | a[k] * Kq[q, w2(k, i)] : k in [1..D] ] : q in [1..nq] ] : i in [1..D] ]);
            if Rank(VerticalJoin(Mzz, Mzv)) ne Rank(Mzz) then Append(~newhy, "z_not_normal(BUG)"); continue; end if;
            // pi(Vz) must have rank D (else z is a zero divisor in degree 1 -- not usable)
            Mz := Matrix(KK, D, nq, [ [ Evaluate(x, Eltseq(a)) : x in r ] : r in rowsVz ]);
            if Rank(Mz) lt D then Append(~newhy, "z_zero_divisor"); continue; end if;
            // basis y = Pm x: y_1..y_{D-1} standard vectors completing a, y_D = z
            kk := [ k : k in [1..D] | a[k] ne 0 ][1];
            Pm := Matrix(KK, D, D, [ [ (k eq j) select KK!1 else KK!0 : k in [1..D] ] : j in [1..D] | j ne kk ] cat [ Eltseq(a) ]);
            Q := Pm^-1;                                  // x = Q y
            Rnew := Matrix(KK, NRel, D^2, [ Eltseq(Transpose(Q) * Matrix(KK, D, D, [ Rp[r, j] : j in [1..D^2] ]) * Q) : r in [1..NRel] ]);
            In := InitialSpace(Rnew, D, [ 0 : j in [1..D-1] ] cat [ 1 ]);
            ok, why := OreTest(In, D, D, LamMax);
            if not ok then
                swap := [ ((j-1) mod D) * D + (j-1) div D + 1 : j in [1..D^2] ];
                Inop := Matrix(KK, Nrows(In), D^2, [ [ In[r, swap[j]] : j in [1..D^2] ] : r in [1..Nrows(In)] ]);
                ok, why2 := OreTest(Inop, D, D, LamMax);
                why := why cat " op:" cat why2;
            end if;
            Append(~newhy, Sprintf("z=[%o] %o", Join([ Sprint(c) : c in Eltseq(a) ], ","), why));
            if ok then found := true; break P; end if;
        end for;
    end for;
    if #comps eq 0 then Append(~newhy, "no_normal_element_of_degree_1"); end if;
    if found then neverdict := "CERTIFIED_REGULAR_BY_NORMAL"; end if;
end if;
printf "NETEST %o %o\n", label, Join(newhy, " | ");
printf "NEVERDICT %o %o (%.1os, total %.1os)\n", label, neverdict, Realtime(tN), Realtime(t0);
quit;
