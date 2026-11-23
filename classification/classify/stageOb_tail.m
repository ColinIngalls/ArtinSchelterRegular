// ---- second-order obstruction tail (appended to the stage-C part of a stage-K job, i.e. everything
// before "// ---- stage K tail"; DoHilbert := false).  Setting as in stageKS_tail.m:
//   X_3 = { R in Gr(NRel, V(x)V) : dim A_3 = dim A_3(R0) }  (rank S3 <= rank at R0),
//   Z = T_R X_3 (mod Hom(R,R)), B = tangent to the GL(V)-orbit, HH2 = dim Z - dim B.
// Near R (rank S3 exactly r0) X_3 is cut out by "the left kernel of S3 (the syzygies) deforms":
// a curve R(t) = R + t phi1 + t^2 phi2 + ... lies in X_3 to order k iff there are
// sigma_s(t) = sigma_s + t sigma1_s + t^2 sigma2_s + ... (s = 1..#Syz, sigma_s a basis of Syz) with
// sigma_s(t) S3(R(t)) = O(t^(k+1)).  S3 is linear in the rows, so to order 2 (phi1 fixed) this is the
// LINEAR system in (phi2, sigma1_s, sigma2_s):
//   order 1:  sigma1_s S3 + sigma_s S3(phi1) = 0
//   order 2:  sigma2_s S3 + sigma1_s S3(phi1) + sigma_s S3(phi2) = 0.
// Locally X_3 = orbit x slice; if HH2 = 1 the slice has a 1-dim Zariski tangent space, so it is a smooth
// curve or Spec k[t]/t^m.  phi1 = any vector of Z outside B (+Hom(R,R)).  No solution => the slice is
// Spec k[t]/t^2 => the orbit of R is open in (X_3)_red near R, hence also in the moduli of algebras with
// Hilbert series 1/(1-t)^D (a closed subscheme of X_3 near R): the orbit closure is a COMPONENT.
// A solution only says "unobstructed to order 2" (length >= 3 or a curve).
// Works at a specialisation of the generic point (Ft = K(t_1..t_n), m = 0) at random integers;
// checks that dim A_3, dim Z, dim B, Hom(R,R) agree with the generic values (computed over Ft too).
// OBMODE := "hh2" (default): phi1 in Z \ (B + Hom); "ks": phi1 = first KS (family) direction outside B
// (positive control: must be unobstructed).  OBSEED: random seed, OBRANGE: values in [1..OBRANGE].
// OBORDER > 2 (only meaningful when HH2 = 1): normalised jets in the slice.  phi_n (n >= 2) in a coordinate
// complement W' of Hom(R,R) + B + <phi1>, sigma^(n)_s in a coordinate complement of Syz; then order n,
//   sigma^(n)_s S3 + sigma_s S3(phi_n) = - sum_{j=1..n-1} sigma^(n-j)_s S3(phi_j),
// is a linear system with at most one solution (checked: the operator is injective).  Since the slice germ
// sits in a smooth curve germ tangent to phi1 (1-dim Zariski tangent space), the first n without a solution
// is its length: slice = Spec k[t]/t^n (orbit closure a component); solutions up to OBORDER suggest a curve.
if not assigned OBMODE then OBMODE := "hh2"; end if;
if not assigned OBSEED then OBSEED := 1; end if;
if not assigned OBRANGE then OBRANGE := 50; end if;
if not assigned OBORDER then OBORDER := 2; end if;
tO := Realtime();
assert m eq 0;
w2 := func< a, b | (a-1)*D + b >;
w3 := func< a, b, cc | ((a-1)*D + (b-1))*D + cc >;
SetSeed(OBSEED);
isFun := Type(Ft) eq FldFunRat;
if isFun then KK := BaseRing(Ft); nt := Rank(Ft); else KK := Ft; nt := 0; end if;
assert Type(KK) ne FldFunRat;
vals := [ KK!Random([1..OBRANGE]) : j in [1..nt] ];
spec := isFun select func< x | Evaluate(Numerator(x), vals) / Evaluate(Denominator(x), vals) > else func< x | x >;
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
// independent rows of Mg (generic), then specialise
sel := []; Msel := ZeroMatrix(Ft, 0, D^2);
for i in [1..NR] do
    M2 := VerticalJoin(Msel, Submatrix(Mg, i, 1, 1, D^2));
    if Rank(M2) gt #sel then Append(~sel, i); Msel := M2; end if;
    if #sel eq NRel then break; end if;
end for;
rrG := [ [ Msel[i, j] : j in [1..D^2] ] : i in [1..NRel] ];
S3g, L3g, Syzg, Ztg, Hg, Bg, rHg, rBg := TangentData(rrG, Ft);
dimZg := Nrows(Ztg) - rHg;
if isFun then for x in &cat rrG do assert Evaluate(Denominator(x), vals) ne 0; end for; end if;
rr := [ [ spec(x) : x in r ] : r in rrG ];
S3, L3, Syz, Zt, HomRR, Bv, rH, rB := TangentData(rr, KK);
dimZ := Nrows(Zt) - rH;
printf "OBPOINT %o vals=%o generic: dimA3=%o syz=%o dimZ=%o dimB=%o homRR=%o HH2=%o | point: dimA3=%o syz=%o dimZ=%o dimB=%o homRR=%o HH2=%o (%.1os)\n",
    label, vals, Nrows(L3g), Nrows(Syzg), dimZg, rBg, rHg, dimZg - rBg, Nrows(L3), Nrows(Syz), dimZ, rB, rH, dimZ - rB, Realtime(tO);
if [Nrows(L3), Nrows(Syz), dimZ, rB, rH] ne [Nrows(L3g), Nrows(Syzg), dimZg, rBg, rHg] then
    printf "OBVERDICT %o BAD_POINT (invariants jump at the specialisation; change OBSEED)\n", label; quit;
end if;
// phi1
HB := Matrix(KK, HomRR cat Bv); rHB := Rank(HB);
if OBMODE eq "ks" then
    // derivatives of the generic rows along the Ft variables, specialised
    cands := [ [ spec(Derivative(x, k)) : x in &cat rrG ] : k in [1..nt] ];   // (none if Ft has no variables)
else
    cands := [ Eltseq(Zt[i]) : i in [1..Nrows(Zt)] ];
end if;
phi1 := [];
for v in cands do
    if Rank(VerticalJoin(HB, Matrix(KK, 1, #v, v))) gt rHB then phi1 := v; break; end if;
end for;
if #phi1 eq 0 then printf "OBVERDICT %o NO_DIRECTION (every candidate lies in B + Hom(R,R))\n", label; quit; end if;
assert Rank(VerticalJoin(Zt, Matrix(KK, 1, #phi1, phi1))) eq Nrows(Zt);   // phi1 is tangent
rows1 := [ [ phi1[(i-1)*D^2 + j] : j in [1..D^2] ] : i in [1..NRel] ];
S3p := BuildS3(rows1, KK);
// linear system  x * A = rhs,  x = (phi2 | sigma1_1..sigma1_ns | sigma2_1..sigma2_ns)
ns := Nrows(Syz); nr := Nrows(S3); nc := Ncols(S3); nU := NRel * D^2;
nx := nU + 2*ns*nr; neq := 2*ns*nc;
A := ZeroMatrix(KK, nx, neq); rhs := ZeroMatrix(KK, 1, neq);
o1 := func< s | (s-1)*nc >; o2 := func< s | ns*nc + (s-1)*nc >;
x1 := func< s | nU + (s-1)*nr >; x2 := func< s | nU + ns*nr + (s-1)*nr >;
zr := [ [ KK!0 : j in [1..D^2] ] : i in [1..NRel] ];
for s in [1..ns] do
    sg := Matrix(KK, 1, nr, Eltseq(Syz[s]));
    InsertBlock(~A, S3, x1(s) + 1, o1(s) + 1);            // sigma1_s S3          (order 1)
    InsertBlock(~rhs, -sg * S3p, 1, o1(s) + 1);           // = - sigma_s S3(phi1)
    InsertBlock(~A, S3, x2(s) + 1, o2(s) + 1);            // sigma2_s S3          (order 2)
    InsertBlock(~A, S3p, x1(s) + 1, o2(s) + 1);           // + sigma1_s S3(phi1)
end for;
for u in [1..nU] do                                       // + sigma_s S3(phi2)
    ph := zr; i := (u - 1) div D^2 + 1; ph[i][(u - 1) mod D^2 + 1] := 1;
    P := Syz * BuildS3(ph, KK);
    for s in [1..ns] do for c in [1..nc] do if P[s, c] ne 0 then A[u, o2(s) + c] := P[s, c]; end if; end for; end for;
end for;
// order 1 alone must be solvable (phi1 tangent)
A1 := ColumnSubmatrix(A, 1, ns*nc); r1 := ColumnSubmatrix(rhs, 1, ns*nc);
ok1 := IsConsistent(A1, r1);
ok2 := IsConsistent(A, rhs);
printf "OBVERDICT %o mode=%o order1=%o order2=%o -> %o  (unknowns %o, equations %o, %.1os)\n", label, OBMODE, ok1, ok2,
    not ok1 select "ERROR_NOT_TANGENT" else (ok2 select "UNOBSTRUCTED_ORDER2" else "OBSTRUCTED_ORDER2"), nx, neq, Realtime(tO);
if OBORDER le 2 or OBMODE ne "hh2" or dimZ - rB ne 1 then quit; end if;
tH := Realtime();
function PivotCols(M)
    E := EchelonForm(M);
    return [ Min([ j : j in [1..Ncols(E)] | E[i, j] ne 0 ]) : i in [1..Rank(E)] ];
end function;
phiPiv := PivotCols(VerticalJoin(HB, Matrix(KK, 1, nU, phi1)));
freePhi := [ j : j in [1..nU] | j notin phiPiv ];
syzPiv := PivotCols(Syz);
freeSig := [ j : j in [1..nr] | j notin syzPiv ];
Pu := [];
for u in [1..nU] do
    ph := zr; i := (u - 1) div D^2 + 1; ph[i][(u - 1) mod D^2 + 1] := 1;
    Append(~Pu, Syz * BuildS3(ph, KK));
end for;
ny := #freePhi + ns*#freeSig;
Lmat := ZeroMatrix(KK, ny, ns*nc);
for a in [1..#freePhi] do
    for s in [1..ns] do for c in [1..nc] do Lmat[a, (s-1)*nc + c] := Pu[freePhi[a]][s, c]; end for; end for;
end for;
for s in [1..ns] do
    for b in [1..#freeSig] do
        y := #freePhi + (s-1)*#freeSig + b;
        for c in [1..nc] do Lmat[y, (s-1)*nc + c] := S3[freeSig[b], c]; end for;
    end for;
end for;
rL := Rank(Lmat);
printf "OBJET %o slice: W'=%o sigma-free=%o unknowns=%o rank=%o injective=%o\n", label, #freePhi, #freeSig, ny, rL, rL eq ny;
if rL ne ny then printf "OBJETVERDICT %o NONINJECTIVE\n", label; quit; end if;
toRows := func< v | [ [ v[(i-1)*D^2 + j] : j in [1..D^2] ] : i in [1..NRel] ] >;
phis := [ Vector(KK, phi1) ];
sig := [ [ Vector(KK, Eltseq(Syz[s])) ] : s in [1..ns] ];      // sig[s][n+1] = sigma^(n)_s
S3phi := [ BuildS3(toRows(Eltseq(phis[1])), KK) ];
res := "UNOBSTRUCTED_TO_ORDER_" cat IntegerToString(OBORDER);
for n in [1..OBORDER] do
    rhs := ZeroMatrix(KK, 1, ns*nc);
    for s in [1..ns] do
        acc := ZeroMatrix(KK, 1, nc);
        for j in [1..Min(n, #phis)] do
            if n - j le #sig[s] - 1 and j le n then
                if j eq n then continue; end if;                  // phi_n is the unknown (n >= 2)
                acc +:= Matrix(KK, 1, nr, Eltseq(sig[s][n - j + 1])) * S3phi[j];
            end if;
        end for;
        if n eq 1 then acc := Matrix(KK, 1, nr, Eltseq(sig[s][1])) * S3phi[1]; end if;
        InsertBlock(~rhs, -acc, 1, (s-1)*nc + 1);
    end for;
    ok, y := IsConsistent(Lmat, rhs);
    if not ok then res := "OBSTRUCTED_AT_ORDER_" cat IntegerToString(n); break; end if;
    yv := Eltseq(y);
    ph := [ KK!0 : j in [1..nU] ];
    for a in [1..#freePhi] do ph[freePhi[a]] := yv[a]; end for;
    if n eq 1 then assert forall{ x : x in ph | x eq 0 };
    else Append(~phis, Vector(KK, ph)); Append(~S3phi, BuildS3(toRows(ph), KK)); end if;
    for s in [1..ns] do
        sv := [ KK!0 : j in [1..nr] ];
        for b in [1..#freeSig] do sv[freeSig[b]] := yv[#freePhi + (s-1)*#freeSig + b]; end for;
        Append(~sig[s], Vector(KK, sv));
    end for;
    printf "OBJET %o order %o solved, phi_%o zero=%o (%.1os)\n", label, n, n, n eq 1 or IsZero(phis[#phis]), Realtime(tH);
end for;
printf "OBJETVERDICT %o %o (%.1os)\n", label, res, Realtime(tH);
w4 := func< a, b, c, d | (((a-1)*D + (b-1))*D + (c-1))*D + d >;
function BuildS4(rows, L)
    S := ZeroMatrix(L, 3*NRel*D^2, D^4);
    row := 0;
    for i in [1..NRel] do for c, d in [1..D] do
        row +:= 1;
        for a, b in [1..D] do x := rows[i][w2(a, b)]; if x ne 0 then S[row, w4(a, b, c, d)] +:= x; end if; end for;
    end for; end for;
    for i in [1..NRel] do for a, d in [1..D] do
        row +:= 1;
        for b, c in [1..D] do x := rows[i][w2(b, c)]; if x ne 0 then S[row, w4(a, b, c, d)] +:= x; end if; end for;
    end for; end for;
    for i in [1..NRel] do for a, b in [1..D] do
        row +:= 1;
        for c, d in [1..D] do x := rows[i][w2(c, d)]; if x ne 0 then S[row, w4(a, b, c, d)] +:= x; end if; end for;
    end for; end for;
    return S;
end function;
// OBPRINT: the formal curve R(t) = R + sum_n t^n phi_n (as solved, mod t^(#phis+1)), row-reduced over KK[t]/t^(n+1):
// E(t) = P(t)^-1 R(t), P(t) = the columns of R(t) at the pivot columns of R (so every relation has a pivot monomial with
// coefficient 1 and the other relations do not contain it).  Printed as noncommutative polynomials in x1..x4.
PT<t> := PolynomialRing(KK);
nT := #phis;
trunc := func< f | &+[ PT | Coefficient(f, k) * t^k : k in [0..Min(Degree(f), nT)] ] >;
function Pade(f, n)                   // f known mod t^(n+1)
    for dd in [0..(n - 2) div 2] do
        // unknowns q_1..q_dd (q_0 = 1): coefficients k = dd+1..2dd of Q*f vanish
        if dd eq 0 then Q := PT!1;
        else
            M := Matrix(KK, dd, dd, [ Coefficient(f, k - j) : k in [dd+1..2*dd], j in [1..dd] ]);
            rhs := Matrix(KK, 1, dd, [ -Coefficient(f, k) : k in [dd+1..2*dd] ]);
            ok, q := IsConsistent(M, rhs);
            if not ok then continue; end if;
            Q := PT!([1] cat Eltseq(q));
        end if;
        PQ := trunc(Q * f);
        if forall{ k : k in [dd+1..n] | Coefficient(PQ, k) eq 0 } then return true, PQ, Q; end if;
    end for;
    return false, _, _;
end function;
if assigned OBPRINT and OBPRINT then
    RT := Matrix(PT, NRel, D^2, [ rr[i][j] + &+[ PT | Eltseq(phis[n])[(i-1)*D^2 + j] * t^n : n in [1..nT] ] : j in [1..D^2], i in [1..NRel] ]);
    piv := PivotCols(Matrix(KK, rr));
    P0 := Matrix(KK, NRel, NRel, [ rr[i][piv[k]] : k in [1..NRel], i in [1..NRel] ]);
    PTm := Matrix(PT, NRel, NRel, [ RT[i, piv[k]] : k in [1..NRel], i in [1..NRel] ]);
    P0i := ChangeRing(P0^-1, PT); Qm := PTm - ChangeRing(P0, PT);
    Inv := P0i; term := P0i;                               // (P0 + Q)^-1 = sum_k (-P0^-1 Q)^k P0^-1, truncated
    for k in [1..nT] do
        term := -P0i * Qm * term; term := Matrix(PT, NRel, NRel, [ trunc(x) : x in Eltseq(term) ]);
        Inv +:= term;
    end for;
    ET := Inv * RT; ET := Matrix(PT, NRel, D^2, [ trunc(x) : x in Eltseq(ET) ]);
    assert forall{ <i, k> : i, k in [1..NRel] | ET[i, piv[k]] eq (i eq k select 1 else 0) };   // pivots = identity
    printf "OBCURVE %o relations of R(t) mod t^%o (row-reduced; K = %o):\n", label, nT + 1, KK;
    for i in [1..NRel] do
        terms := [];
        for a, b in [1..D] do
            f := ET[i, w2(a, b)];
            if f ne 0 then Append(~terms, Sprintf("(%o)*x%o*x%o", f, a, b)); end if;
        end for;
        printf "OBREL %o %o: %o\n", label, i, &cat[ (k eq 1 select "" else " + ") cat terms[k] : k in [1..#terms] ];
    end for;
    // rational reconstruction (Pade): each entry of E(t) as P/Q with deg P, deg Q <= dd, Q(0) = 1, using 2*dd+1
    // coefficients and checking the remaining ones (needs nT >= 2*dd + 3).  Then the exact family over KK(t): its
    // dim A_3, dim A_4 (generic in t) and the family relations, denominators cleared row by row.
    FT<t> := FunctionField(KK);
    ER := ZeroMatrix(FT, NRel, D^2); okAll := true; maxd := 0;
    for i in [1..NRel] do for j in [1..D^2] do
        if ET[i, j] eq 0 then continue; end if;
        ok, Pp, Qq := Pade(ET[i, j], nT);
        if not ok then okAll := false; break i; end if;
        maxd := Max([maxd, Degree(Pp), Degree(Qq)]);
        ER[i, j] := FT!Pp / FT!Qq;
    end for; end for;
    if not okAll then printf "OBRATIONAL %o NO (some entry is not a rational function of degree <= %o in t)\n", label, (nT - 2) div 2;
    else
        rowsT := [ [ ER[i, j] : j in [1..D^2] ] : i in [1..NRel] ];
        rk3 := Rank(BuildS3(rowsT, FT)); rk4 := Rank(BuildS4(rowsT, FT));
        printf "OBRATIONAL %o YES max degree %o; exact family over K(t): dim A_3 = %o, dim A_4 = %o (want 20, 35)\n", label, maxd, D^3 - rk3, D^4 - rk4;
        for i in [1..NRel] do
            den := LCM([ Denominator(ER[i, j]) : j in [1..D^2] | ER[i, j] ne 0 ]);
            terms := [];
            for a, b in [1..D] do
                f := ER[i, w2(a, b)];
                if f ne 0 then Append(~terms, Sprintf("(%o)*x%o*x%o", Numerator(f * FT!den), a, b)); end if;
            end for;
            printf "OBRATREL %o %o: %o\n", label, i, &cat[ (k eq 1 select "" else " + ") cat terms[k] : k in [1..#terms] ];
        end for;
    end if;
end if;
// ---- degree-4 flatness along the (unique, normalised) formal curve r + sum_{n<=#phis} t^n phi_n of X_3 in the slice:
// does rank S4 stay = rank at R, i.e. does every left-kernel vector of S4 lift?  S4: rows r_i(x)x_c(x)x_d,
// x_a(x)r_i(x)x_d, x_a(x)x_b(x)r_i -> V^(x)4.  The first order n where a lift fails: the curve leaves
// {dim A_4 = dim A_4(R)} at order n, so (jets in the slice being unique) the moduli of algebras with the
// Hilbert series of R meets the slice in a fat point of length <= n: the orbit closure is a COMPONENT.
if not assigned OBDEG4 then OBDEG4 := true; end if;
if not OBDEG4 then quit; end if;
t4 := Realtime();
S4 := BuildS4(rr, KK);
Syz4 := KernelMatrix(S4);
printf "OBDEG4 %o dimA4=%o syz4=%o\n", label, D^4 - Rank(S4), Nrows(Syz4);
S4phi := [ BuildS4(toRows(Eltseq(phis[1])), KK) ];
for j in [2..#phis] do Append(~S4phi, BuildS4(toRows(Eltseq(phis[j])), KK)); end for;
piv4 := PivotCols(Syz4); E4 := EchelonForm(Syz4);   // reduced: pivot k is 1, zero at the other pivots
res4 := "FLAT_IN_DEGREE4_TO_ORDER_" cat IntegerToString(#phis);
sg := [ Matrix(KK, 1, Ncols(Syz4), Eltseq(Syz4[s])) : s in [1..Nrows(Syz4)] ];   // current lifts, stacked by order
lifts := [ [ sg[s] ] : s in [1..Nrows(Syz4)] ];
for n in [1..#phis] do
    bad := 0;
    for s in [1..#lifts] do
        acc := ZeroMatrix(KK, 1, D^4);
        for j in [1..n] do acc +:= lifts[s][n - j + 1] * S4phi[j]; end for;
        ok, y := IsConsistent(S4, -acc);
        if not ok then bad +:= 1; continue; end if;
        // normalise: remove the Syz4 part via the pivot coordinates
        yv := Eltseq(y);
        for k in [1..#piv4] do
            if yv[piv4[k]] ne 0 then
                yv := Eltseq(Vector(KK, yv) - yv[piv4[k]] * E4[k]);
            end if;
        end for;
        Append(~lifts[s], Matrix(KK, 1, #yv, yv));
    end for;
    if bad gt 0 then res4 := "NOT_FLAT_IN_DEGREE4_AT_ORDER_" cat IntegerToString(n) cat " (" cat IntegerToString(bad) cat " of " cat IntegerToString(#lifts) cat " syzygies fail)"; break; end if;
    printf "OBDEG4 %o order %o ok (%.1os)\n", label, n, Realtime(t4);
end for;
printf "OBDEG4VERDICT %o %o (%.1os)\n", label, res4, Realtime(t4);
quit;
