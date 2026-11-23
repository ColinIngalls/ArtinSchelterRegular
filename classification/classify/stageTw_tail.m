// ---- TWIST tail (stageTw_tail.m, 2026-11-22): first 141 lines = stageOb2_tail.m (point, Z, H = Hom + B + KS).
// stage-K job, like stageOb_tail.m; make_stageOb2.sh).  Lines up to OBPOINT are those of stageOb_tail.m.
// Setting: generic point R of a family F (Ft = K(t..) or F(t..), F = K(s)), specialised at random integers (nested).  Tangent space
// Z of X_3 at R (incl. Hom(R,R)), H = span(Hom(R,R) + B + KS) = tangent space of the image of F x GL(V)
// (KS = derivatives of the rows along t_j).  Extra directions: e_1..e_h, a basis of Z mod H.
// If h = 0 the family is a component (KS test).  For a direction v = x.e + k (k in H) the order-2 condition
// (stageOb_tail.m: sigma2 S3 + sigma S3(phi2) = - sigma1(v) S3(v), sigma1 linear in v) is quadratic:
//   ob(v) = ob(x.e) + 2 beta(k, x.e) + ob(k),  and ob(k) = 0 in the cokernel because every k in H is the tangent
// of a curve in the image of F x GL(V) (smooth source).  So for FIXED x the condition is LINEAR in
// (phi2, sigma2, y), k = sum y_j k_j:
//   sigma2_s S3 + sigma_s S3(phi2) + sum_j y_j (sigma1_s(e) S3(k_j) + sigma1_s(k_j) S3(e)) = - sigma1_s(e) S3(e).
// (sigma1 changed by a syzygy tau only adds tau S3(e), which is in the row space of S3 since e is tangent.)
// No solution for x = e (h = 1)  =>  every tangent direction outside H is obstructed at order 2, so the tangent
// cone of (X_3)_red at R is H: the image of F x GL(V) is open in (X_3)_red near R and the closure of F is an
// irreducible COMPONENT (F is MAXIMAL).  A solution only means "unobstructed to order 2" in direction e + k.
// h >= 2: tested at the basis directions and OB2RAND random combinations (verdict marked PARTIAL).
// Checks: ob(k) = 0 for random k in H (the vanishing used above); dim invariants at the point = generic.
if not assigned OBSEED then OBSEED := 1; end if;
if not assigned OBRANGE then OBRANGE := 50; end if;
tO := Realtime();
w2 := func< a, b | (a-1)*D + b >;
w3 := func< a, b, cc | ((a-1)*D + (b-1))*D + cc >;
SetSeed(OBSEED);
KSPRANGE := OBRANGE;
// specialisation, level by level, down to a field that is not a rational function field
function SpecVals(L)
    vs := [* *];
    while Type(L) eq FldFunRat do
        Append(~vs, [ BaseRing(L)!Random([1..OBRANGE]) : j in [1..Rank(L)] ]);
        L := BaseRing(L);
    end while;
    return vs, L;
end function;
vals, KK := SpecVals(Ft);
function Spec(x)
    lev := 1;
    while Type(Parent(x)) eq FldFunRat do
        d := Evaluate(Denominator(x), vals[lev]);
        error if d eq 0, "KSP: specialisation hits a denominator (change KSPSEED)";
        x := Evaluate(Numerator(x), vals[lev]) / d;
        lev +:= 1;
    end while;
    return KK!x;
end function;
// S3(rows) and the quantities of stageKS_tail.m, over any field
function BuildS3(rows, L)
    S := ZeroMatrix(L, 2*NRel*D, D^3);
    row := 0;
    for i in [1..NRel] do for cc in [1..D] do
        row +:= 1;
        for a, b in [1..D] do if rows[i][w2(a, b)] ne 0 then S[row, w3(a, b, cc)] +:= rows[i][w2(a, b)]; end if; end for;
    end for; end for;
    for i in [1..NRel] do for a in [1..D] do
        row +:= 1;
        for b, cc in [1..D] do if rows[i][w2(b, cc)] ne 0 then S[row, w3(a, b, cc)] +:= rows[i][w2(b, cc)]; end if; end for;
    end for; end for;
    return S;
end function;
function TangentData(rows, L)
    S3 := BuildS3(rows, L);
    L3 := KernelMatrix(Transpose(S3));
    Syz := KernelMatrix(S3);
    nU := NRel * D^2;
    // tangent conditions: for each unit phi = e_u, sigma_s S3(e_u) . l = 0 for l in L3
    Mc := ZeroMatrix(L, nU, Nrows(Syz) * Nrows(L3));
    zr := [ [ L!0 : j in [1..D^2] ] : i in [1..NRel] ];
    for u in [1..nU] do
        ph := zr; i := (u - 1) div D^2 + 1; ph[i][(u - 1) mod D^2 + 1] := 1;
        P := Syz * BuildS3(ph, L) * Transpose(L3);
        for s in [1..Nrows(Syz)] do for l in [1..Nrows(L3)] do Mc[u, (s-1)*Nrows(L3) + l] := P[s, l]; end for; end for;
    end for;
    Zt := KernelMatrix(Mc);                       // rows = tangent vectors (incl. Hom(R,R))
    zero16 := [ L!0 : j in [1..D^2] ];
    HomRR := [ &cat[ k eq i select rows[j] else zero16 : k in [1..NRel] ] : i, j in [1..NRel] ];
    Bv := [];
    for p, q in [1..D] do
        phis := [];
        for i in [1..NRel] do
            ph := zero16;
            for a, b in [1..D] do
                cf := rows[i][w2(a, b)];
                if cf eq 0 then continue; end if;
                if a eq q then ph[w2(p, b)] +:= cf; end if;
                if b eq q then ph[w2(a, p)] +:= cf; end if;
            end for;
            Append(~phis, ph);
        end for;
        Append(~Bv, &cat phis);
    end for;
    rH := Rank(Matrix(L, HomRR)); rB := Rank(Matrix(L, HomRR cat Bv)) - rH;
    return S3, L3, Syz, Zt, HomRR, Bv, rH, rB;
end function;
// independent rows of Mg over Ft
sel := []; Msel := ZeroMatrix(Ft, 0, D^2);
for i in [1..NR] do
    M2 := VerticalJoin(Msel, Submatrix(Mg, i, 1, 1, D^2));
    if Rank(M2) gt #sel then Append(~sel, i); Msel := M2; end if;
    if #sel eq NRel then break; end if;
end for;
rrG := [ [ Msel[i, j] : j in [1..D^2] ] : i in [1..NRel] ];
function DerivS(x, j)
    num := Numerator(x); den := Denominator(x);
    dp := function(f)
        cs := Coefficients(f); ms := Monomials(f);
        return &+[ Parent(f) | Derivative(cs[k], j) * ms[k] : k in [1..#cs] ];
    end function;
    return (Ft!dp(num) * Ft!den - Ft!num * Ft!dp(den)) / Ft!den^2;
end function;
if Type(Ft) eq FldFunRat then derivs := [ func< x | Derivative(x, k) > : k in [1..Rank(Ft)] ]; else derivs := []; end if;
if Type(Ft) eq FldFunRat and m gt 0 and not (Ft cmpeq F) and Type(BaseRing(Ft)) eq FldFunRat and BaseRing(Ft) cmpeq F then
    derivs cat:= [ func< x | DerivS(x, j) > : j in [1..m] ];
end if;
rr := [ [ Spec(x) : x in r ] : r in rrG ];
KSv := [ [ Spec(dd(x)) : x in &cat rrG ] : dd in derivs ];
S3, L3, Syz, Zt, HomRR, Bv, rH, rB := TangentData(rr, KK);
dimZ := Nrows(Zt) - rH;
spec := Spec; nt := #derivs;
printf "OB2POINT %o dimA3=%o syz=%o dimZ=%o dimB=%o homRR=%o HH2=%o (expected HH2=%o KSrank=%o) (%.1os)\n",
    label, Nrows(L3), Nrows(Syz), dimZ, rB, rH, dimZ - rB, OBEXP_HH2, OBEXP_KS, Realtime(tO);
if Nrows(L3) ne 20 or dimZ - rB ne OBEXP_HH2 then
    printf "OB2VERDICT %o BAD_POINT (invariants jump at the specialisation; change OBSEED)\n", label; quit;
end if;
if not assigned OB2RAND then OB2RAND := 4; end if;
nU := NRel * D^2; ns := Nrows(Syz); nr := Nrows(S3); nc := Ncols(S3);
toRows := func< v | [ [ v[(i-1)*D^2 + j] : j in [1..D^2] ] : i in [1..NRel] ] >;
// KS directions at the point (derivatives over Ft, specialised)
Hl := HomRR cat Bv cat KSv;
HM := Matrix(KK, Hl); rHM := Rank(HM);
ZM := Matrix(KK, Nrows(Zt), nU, [ Eltseq(Zt[i]) : i in [1..Nrows(Zt)] ]);
assert Rank(VerticalJoin(ZM, HM)) eq Nrows(Zt);                 // H inside Z
// basis of H (independent rows) and extra directions (rows of Zt completing H)
Hb := []; Mb := ZeroMatrix(KK, 0, nU);
for v in Hl do M2 := VerticalJoin(Mb, Matrix(KK, 1, nU, v)); if Rank(M2) gt #Hb then Append(~Hb, v); Mb := M2; end if; end for;
ext := []; Me := Mb;
for i in [1..Nrows(Zt)] do
    M2 := VerticalJoin(Me, Matrix(KK, 1, nU, Eltseq(Zt[i])));
    if Rank(M2) gt Rank(Me) then Append(~ext, Eltseq(Zt[i])); Me := M2; end if;
end for;
h := #ext;
printf "OB2DIMS %o dimZ=%o dimB=%o KSrank=%o HH2=%o extra=%o (dim H incl Hom=%o)\n", label, dimZ, rB, rHM - rH - rB, dimZ - rB, h, #Hb;
if rHM - rH - rB ne OBEXP_KS then printf "OB2VERDICT %o BAD_POINT (KS rank %o at the point, expected %o)\n", label, rHM - rH - rB, OBEXP_KS; quit; end if;
// Twist directions.  Der(A)_0 = { X in gl(V) : (X(x)1 + 1(x)X) R in R } at the point.  For X in Der, the Zhang twist
// of A by exp(tX) has relations (1(x)exp(-tX)) R, a curve in X_3 (twisting preserves the Hilbert series), with
// tangent -(1(x)X) R at t = 0.  If Hom + B + KS + {(1(x)X)R} spans Z (incl. Hom), the image of
// F x GL(V) x (twists) has dimension >= dim Z at R, hence its closure is an irreducible COMPONENT
// (the family is maximal UP TO TWIST).  Der at the point is compared with the generic dimension (cc_lie_gen).
Qa := KernelMatrix(Transpose(Matrix(KK, rr)));            // annihilator of R in (V(x)V)^*
nQ := Nrows(Qa);
Lv := []; Tv := [];                                        // (X(x)1 + 1(x)X)R and (1(x)X)R for X = E_pq
for p, q in [1..D] do
    phL := []; phT := [];
    for i in [1..NRel] do
        a1 := [ KK!0 : j in [1..D^2] ]; a2 := a1;
        for a, b in [1..D] do
            cf := rr[i][w2(a, b)];
            if cf eq 0 then continue; end if;
            if a eq q then a1[w2(p, b)] +:= cf; end if;
            if b eq q then a2[w2(a, p)] +:= cf; end if;
        end for;
        Append(~phL, [ a1[j] + a2[j] : j in [1..D^2] ]); Append(~phT, a2);
    end for;
    Append(~Lv, phL); Append(~Tv, phT);
end for;
DerM := Matrix(KK, D^2, NRel * nQ, [ &cat[ Eltseq(Qa * Matrix(KK, D^2, 1, Lv[k][i])) : i in [1..NRel] ] : k in [1..D^2] ]);
Der := KernelMatrix(DerM);
printf "TWDER %o dim Der(A)_0 at the point = %o\n", label, Nrows(Der);
TwV := [];
for k in [1..Nrows(Der)] do
    X := Matrix(KK, D, D, Eltseq(Der[k]));                 // X[p,q] = coefficient of E_pq
    nil := IsZero(X^D); ss := IsZero(X - ScalarMatrix(KK, D, Trace(X)/D));
    tv := &cat[ [ &+[ KK | Der[k][(p-1)*D + q] * Tv[(p-1)*D + q][i][j] : p, q in [1..D] ] : j in [1..D^2] ] : i in [1..NRel] ];
    inZ := Rank(VerticalJoin(ZM, Matrix(KK, 1, nU, tv))) eq Rank(ZM);
    inH := Rank(VerticalJoin(HM, Matrix(KK, 1, nU, tv))) eq rHM;
    mp := MinimalPolynomial(X);
    printf "TWX %o X%o = %o  minpoly %o  nilpotent %o scalar %o | twist tangent in Z: %o, in H: %o\n", label, k, Eltseq(X), mp, nil, ss, inZ, inH;
    assert inZ;
    Append(~TwV, tv);
end for;
rT := Rank(Matrix(KK, Hl cat TwV));
newT := rT - rHM;
printf "TWDIMS %o dimZ(incl Hom)=%o dimH=%o dim(H + twists)=%o new twist directions %o, extra left %o\n", label, Rank(ZM), rHM, rT, newT, Rank(ZM) - rT;
if rT eq Rank(ZM) then
    printf "TWVERDICT %o COMPONENT_UP_TO_TWIST (H + twist directions = Z: the twists of the family form a component)\n", label;
else
    printf "TWVERDICT %o NOT_EXPLAINED (%o extra direction(s) beyond the twists)\n", label, Rank(ZM) - rT;
end if;
quit;
