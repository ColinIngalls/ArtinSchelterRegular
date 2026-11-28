Qx<t> := PolynomialRing(Rationals()); fz := Factorization(Evaluate(Polynomial([0,1]), t)*0 + (t^4-t^2+1))[1][1];
if Degree(fz) gt 1 then K1<z> := NumberField(fz); else K1 := Rationals(); z := K1!Roots(fz)[1][1]; end if;
K := K1;
Q := K;
Ft := RationalFunctionField(Q, 1); AssignNames(~Ft, ["mu"]);
C_mu := Ft.1; 
z := Ft!z;
D := 4; NRel := 6; t0 := Realtime(); label := "F91NF"; LamMax := 3;
idx := func< i, j | 4*(i-1) + j >;
Mg := ZeroMatrix(Ft, 6, 16);
Mg[1, 1] := Ft!(1);
Mg[1, 8] := Ft!((C_mu - z^3)*C_mu);
Mg[1, 14] := Ft!((C_mu - z^3)*z^5);
Mg[2, 2] := Ft!(1);
Mg[2, 12] := Ft!(-z);
Mg[2, 15] := Ft!(z*z^3);
Mg[2, 16] := Ft!(-z);
Mg[3, 3] := Ft!(1);
Mg[3, 9] := Ft!(-z);
Mg[3, 6] := Ft!(C_mu - z^3);
Mg[4, 4] := Ft!(1);
Mg[4, 13] := Ft!(-z*C_mu);
Mg[4, 6] := Ft!(z^3*(C_mu + 1));
Mg[5, 5] := Ft!(1);
Mg[5, 2] := Ft!(-z*C_mu);
Mg[5, 16] := Ft!(-z^2*C_mu*(C_mu - 1));
Mg[6, 7] := Ft!(1);
Mg[6, 10] := Ft!(z^11);
Mg[6, 8] := Ft!(C_mu);
Mg[6, 14] := Ft!(z^2);
Mg := EchelonForm(Mg); assert Rank(Mg) eq 6;
LMAX := 5; SKEWONLY := true;
// ---- stage K tail (appended to a stage-C candidate job with DoHilbert := false):
// Koszul certificate at the generic point.  A = T(V)/(R), A^! = T(V*)/(R^perp),
// R^perp = right kernel of the generic relation matrix (pairing x_a^* x_b^* . x_c x_d
// = delta_ac delta_bd).
// NECESSARY conditions (a regular A with D generators and C(D,2) quadratic
// relations has minimal resolution A <- A(-1)^D <- A(-2)^.. <- .. <- A(-D) by
// Gorenstein symmetry, so it is Koszul and A^! = E(A) is Frobenius):
//   a. H_{A^!} = (1+t)^D           -- else DEAD_DUAL_HILBERT;
//   b. A^! Frobenius: the pairings A^!_i x A^!_{D-i} -> A^!_D nondegenerate
//                                   -- else DEAD_DUAL_FROBENIUS.
//   Both from GroebnerBasis(rels!, D+1): exact dims in degree <= D+1 and exact
//   normal forms in degree D.
// SUFFICIENT: for one of the D! variable orders, on A^! or its opposite
// (reversed words), GroebnerBasis(rels!, 3) has only degree-2 elements (the
// degree-3 overlaps resolve => a GB by the diamond lemma) => A^! PBW => A^!
// and A Koszul; with a, b and Smith (Koszul A is AS-Gorenstein iff A^! is
// Frobenius) => CERTIFIED_REGULAR.  Otherwise NOT_PBW (still a candidate).
function StdWords(LMs, n)
    res := [];
    for w in CartesianPower([1..D], n) do
        ws := [w[i] : i in [1..n]]; std := true;
        for lm in LMs do
            l := #lm; if l gt n then continue; end if;
            for st in [1..(n-l+1)] do if ws[st..st+l-1] eq lm then std := false; break; end if; end for;
            if not std then break; end if;
        end for;
        if std then Append(~res, ws); end if;
    end for;
    return res;
end function;

tK := Realtime();
Kmat := KernelMatrix(Transpose(Mg));              // rows v with Mg v^T = 0, i.e. R^perp
nDual := Nrows(Kmat);
printf "KOSZUL %o dual_relations=%o\n", label, nDual;
FAd := FreeAlgebra(Ft, D);
ys := [ FAd.i : i in [1..D] ];
expH := [ Binomial(D, i) : i in [0..D] ] cat [0];
dualRels := func< pm, op | [ &+[ FAd | Kmat[r, j] * (op select ys[pm[(j-1) mod D + 1]] * ys[pm[(j-1) div D + 1]]
                                        else ys[pm[(j-1) div D + 1]] * ys[pm[(j-1) mod D + 1]])
                   : j in [1..D^2] | Kmat[r, j] ne 0 ] : r in [1..nDual] ] >;
// ---- necessary conditions
GB0 := GroebnerBasis(dualRels([1..D], false), D+1);
LM0 := [ ElementToSequence(LeadingMonomial(g)) : g in GB0 ];
B := [ StdWords(LM0, n) : n in [0..D+1] ];
H := [ #B[n+1] : n in [0..D+1] ];
printf "KOSZUL %o dual hilbert %o (%.1os)\n", label, H, Realtime(tK);
kverdict := "";
if H ne expH then
    kverdict := "DEAD_DUAL_HILBERT"; kwhy := Sprintf("hilbert=%o", H);
else
    top := B[D+1][1];
    word := func< w | &*[ FAd | ys[a] : a in w ] >;
    // coefficient of the word top in f (f in normal form)
    coefTop := func< f | &+[ Ft | Coefficients(f)[k] : k in [1..#Monomials(f)]
                             | ElementToSequence(Monomials(f)[k]) eq top ] >;
    for i in [1..D-1] do
        Pm := Matrix(Ft, #B[i+1], #B[D-i+1],
              [ [ coefTop(NormalForm(word(u) * word(v), GB0)) : v in B[D-i+1] ] : u in B[i+1] ]);
        if Rank(Pm) ne #B[i+1] then
            kverdict := "DEAD_DUAL_FROBENIUS"; kwhy := Sprintf("pairing_%o_%o_degenerate", i, D-i); break;
        end if;
    end for;
end if;
// ---- sufficient: a quadratic GB in some order
tried := 0;
if kverdict eq "" then
    kverdict := "NOT_PBW";
    for op in [false, true] do
    for pi in Sym(D) do
        tried +:= 1;
        pm := [ i^pi : i in [1..D] ];
        GBd := GroebnerBasis(dualRels(pm, op), 3);
        if forall{g : g in GBd | Degree(g) eq 2} then
            kverdict := "CERTIFIED_REGULAR"; kwhy := Sprintf("order=%o op=%o", pm, op);
            break op;
        end if;
    end for;
    end for;
end if;
if kverdict eq "NOT_PBW" then kwhy := Sprintf("no quadratic GB in %o orders", tried); end if;
printf "KVERDICT %o %o %o (%.1os, total %.1os)\n", label, kverdict, kwhy, Realtime(tK), Realtime(t0);
// ---- stage R tail: finite regularity certificates (fromClaude/finite_regularity_certificates.md).
// Appended after the stage-K tail (its final quit; removed), so Mg, Ft, label,
// kverdict (and the generic A^! Hilbert (1+t)^D / Frobenius checks) are available.
// Only a missing Koszul certificate separates a NOT_PBW candidate from CERTIFIED_REGULAR
// (Smith: Koszul + A^! Frobenius => AS-regular).
//
// Test D (degeneration + semicontinuity).  The torus (G_m)^D acts on V(x)V with weight
// lam_a + lam_b on x_a x_b and preserves the family, so lim_{t->0} lam(t).R = in_lam(R)
// (span of the lowest-weight parts) lies in the closure of the image of the component in
// Gr(NRel, V(x)V), an irreducible family of NRel-dim relation spaces containing the generic
// R.  (This subsumes the note's face restrictions of the coefficient vector: when the face
// point has rank NRel its relation space IS in_lam(R); in_lam(R) always has rank NRel.)
// Lemma: if p = in_lam(R) has H_{A_p^!} = (1+t)^D and A_p is Koszul (A_p^! has a quadratic
// GB in some order), then, as H_{A^!} = (1+t)^D generically too, the Koszul complex is
// exact at the generic point (semicontinuity, induction on the internal degree).
// lam runs over [-LamMax..LamMax]^(D-1) x {0} (lam and lam + const give the same space);
// distinct initial spaces are tested, not a proof that no degeneration works.
//
// Test O (Ore extension), at the generic point, for each i and for A and A^op:
//   1. no x_i x_i term;  2.-3. the projections of R onto x_i(x)V' and V'(x)x_i have rank
//   D-1 and the same kernel R' = R cap V'(x)V' (dim NRel-(D-1)), so the other relations
//   are x_i v_a - sigma(v_a) x_i - delta(v_a) with sigma invertible;
//   4. (sigma(x)sigma)(R') = R';  5. (delta(x)1 + sigma(x)delta)(R') in R'V' + V'R';
//   6. B' = T(V')/(R') regular of dim D-1, certified recursively by CertReg: in dim 2,
//      Zhang (k<x,y>/(x^T M x) is AS-regular iff M is invertible); otherwise
//      H_{B'^!} = (1+t)^(D-1), B'^! Frobenius and B' Koszul by a quadratic GB of B'^! or of
//      a degeneration of B' (Test D for the torus orbit closure of B'), or again by an Ore
//      structure; in dim 3 the ATV criterion (standard + nondegenerate point scheme)
//      decides.  Then A = B'[x_i; sigma, delta] is AS-regular.
//   NB: if B' has a quadratic GB then so has A (x_i largest), so for NOT_PBW candidates
//   the certificate has to come from a degeneration or from the dim-2 Zhang criterion
//   (e.g. k<x1,x4>/(x1^2 + c x4^2) in st003: no torus degeneration, as sqrt(-c) is needed).
// Neither test proves non-regularity.
if not assigned LamMax then LamMax := 3; end if;
if not assigned RunOnCertified then RunOnCertified := false; end if;
tR := Realtime();

function StdW(LMs, n, d)          // words of length d in n letters avoiding the LMs
    res := [];
    for w in CartesianPower([1..n], d) do
        ws := [w[i] : i in [1..d]]; std := true;
        for lm in LMs do
            l := #lm; if l gt d then continue; end if;
            for st in [1..(d-l+1)] do if ws[st..st+l-1] eq lm then std := false; break; end if; end for;
            if not std then break; end if;
        end for;
        if std then Append(~res, ws); end if;
    end for;
    return res;
end function;

// relations of A^! in the free algebra FAd, variables renamed by pm, words reversed if op
function DualRelsR(FAd, Kmat, n, pm, op)
    ys := [ FAd.i : i in [1..n] ];
    return [ &+[ FAd | Kmat[r, j] * (op select ys[pm[(j-1) mod n + 1]] * ys[pm[(j-1) div n + 1]]
                                     else ys[pm[(j-1) div n + 1]] * ys[pm[(j-1) mod n + 1]])
                 : j in [1..n^2] | Kmat[r, j] ne 0 ] : r in [1..Nrows(Kmat)] ];
end function;

// A^! for R = rowspace(Rm) (n^2 columns): Hilbert series up to degree n+1, Frobenius
function DualHF(Rm, n)
    Kmat := KernelMatrix(Transpose(Rm));
    FAd := FreeAlgebra(BaseRing(Rm), n);
    GB := GroebnerBasis(DualRelsR(FAd, Kmat, n, [1..n], false), n+1);
    LM := [ ElementToSequence(LeadingMonomial(g)) : g in GB ];
    Bw := [ StdW(LM, n, d) : d in [0..n+1] ];
    H := [ #b : b in Bw ];
    if H ne [ Binomial(n, i) : i in [0..n] ] cat [0] then return H, false; end if;
    top := Bw[n+1][1];
    word := func< w | &*[ FAd | FAd.a : a in w ] >;
    coefTop := func< f | &+[ BaseRing(Rm) | Coefficients(f)[k] : k in [1..#Monomials(f)]
                             | ElementToSequence(Monomials(f)[k]) eq top ] >;
    for i in [1..n-1] do
        Pm := Matrix(BaseRing(Rm), #Bw[i+1], #Bw[n-i+1],
              [ [ coefTop(NormalForm(word(u) * word(v), GB)) : v in Bw[n-i+1] ] : u in Bw[i+1] ]);
        if Rank(Pm) ne #Bw[i+1] then return H, false; end if;
    end for;
    return H, true;
end function;

// quadratic GB of A^! in one of the n! orders (or on the opposite); H from its leading words
function PBWSearch(Rm, n)
    Kmat := KernelMatrix(Transpose(Rm));
    FAd := FreeAlgebra(BaseRing(Rm), n);
    for op in [false, true] do
        for pi in Sym(n) do
            pm := [ i^pi : i in [1..n] ];
            GB := GroebnerBasis(DualRelsR(FAd, Kmat, n, pm, op), 3);
            if forall{g : g in GB | Degree(g) eq 2} then
                LM := [ ElementToSequence(LeadingMonomial(g)) : g in GB ];
                return true, Sprintf("order=%o op=%o", pm, op), [ #StdW(LM, n, d) : d in [0..n+1] ];
            end if;
        end for;
    end for;
    return false, "", [];
end function;

// in_lam(R): echelon with columns sorted by weight, keep each row's lowest-weight part
function InitialSpace(Rm, n, lam)
    wt := [ lam[(j-1) div n + 1] + lam[(j-1) mod n + 1] : j in [1..n^2] ];
    perm := [1..n^2];
    Sort(~perm, func< x, y | wt[x] ne wt[y] select wt[x] - wt[y] else x - y >);
    E := EchelonForm(Matrix(BaseRing(Rm), Nrows(Rm), n^2, [ [ Rm[r, perm[j]] : j in [1..n^2] ] : r in [1..Nrows(Rm)] ]));
    rows := [];
    for r in [1..Nrows(E)] do
        pv := [ j : j in [1..n^2] | E[r, j] ne 0 ];
        if #pv eq 0 then continue; end if;
        w0 := wt[perm[pv[1]]];
        row := [ BaseRing(Rm)!0 : j in [1..n^2] ];
        for j in pv do if wt[perm[j]] eq w0 then row[perm[j]] := E[r, j]; end if; end for;
        Append(~rows, row);
    end for;
    return EchelonForm(Matrix(BaseRing(Rm), #rows, n^2, rows));
end function;

// Test D: search the initial spaces for a Koszul point with H_{A_p^!} = (1+t)^n
function DegenSearch(Rm, n, L)
    expH := [ Binomial(n, i) : i in [0..n] ] cat [0];
    R0 := EchelonForm(Rm);
    seen := [ R0 ];
    npbw := 0; nbadH := 0;
    for v in CartesianPower([-L..L], n-1) do
        lam := [ v[i] : i in [1..n-1] ] cat [0];
        In := InitialSpace(Rm, n, lam);
        if exists{S : S in seen | S eq In} then continue; end if;
        Append(~seen, In);
        ok, why, H := PBWSearch(In, n);
        if not ok then continue; end if;
        npbw +:= 1;
        if H ne expH then nbadH +:= 1; continue; end if;
        return true, Sprintf("lam=%o %o initial_spaces_tried=%o", lam, why, #seen - 1);
    end for;
    return false, Sprintf("initial_spaces=%o pbw=%o pbw_wrong_dual_hilbert=%o", #seen - 1, npbw, nbadH);
end function;

forward CertReg;

// Test O for x_i, R = rowspace(Rb) (independent rows), n variables
function OreTest(Rb, n, i, L)
    Fb := BaseRing(Rb); nr := Nrows(Rb);
    col := func< a, b | (a-1)*n + b >;
    if exists{r : r in [1..nr] | Rb[r, col(i, i)] ne 0} then return false, "xi^2_term"; end if;
    Vp := [ a : a in [1..n] | a ne i ]; k := n - 1;
    P1 := Matrix(Fb, nr, k, [ [ Rb[r, col(i, b)] : b in Vp ] : r in [1..nr] ]);
    P2 := Matrix(Fb, nr, k, [ [ Rb[r, col(a, i)] : a in Vp ] : r in [1..nr] ]);
    if Rank(P1) ne k or Rank(P2) ne k or Rank(HorizontalJoin(P1, P2)) ne k then
        return false, Sprintf("projections_rank_%o_%o_%o", Rank(P1), Rank(P2), Rank(HorizontalJoin(P1, P2)));
    end if;
    Rp := KernelMatrix(P1) * Rb;                      // R' (supported on V'(x)V')
    lc := func< p, q | (p-1)*k + q >;                  // local index on V'(x)V'
    Rp3 := Matrix(Fb, Nrows(Rp), k^2, [ [ Rp[r, col(Vp[(j-1) div k + 1], Vp[(j-1) mod k + 1])] : j in [1..k^2] ] : r in [1..Nrows(Rp)] ]);
    G := Solution(P1, IdentityMatrix(Fb, k));          // G * P1 = I
    Ra := G * Rb;                                     // x_i v_a - sigma(v_a) x_i - delta(v_a)
    S := Matrix(Fb, k, k, [ [ -Ra[a, col(Vp[a2], i)] : a2 in [1..k] ] : a in [1..k] ]);
    dl := [ [ -Ra[a, col(Vp[(j-1) div k + 1], Vp[(j-1) mod k + 1])] : j in [1..k^2] ] : a in [1..k] ];
    inRow := func< M, v | Rank(VerticalJoin(M, Matrix(Fb, 1, Ncols(M), v))) eq Rank(M) >;
    // 4. (sigma (x) sigma)(R') = R'
    for r in [1..Nrows(Rp3)] do
        Mr := Matrix(Fb, k, k, [ Rp3[r, j] : j in [1..k^2] ]);
        T := Transpose(S) * Mr * S;
        if not inRow(Rp3, [ T[(j-1) div k + 1, (j-1) mod k + 1] : j in [1..k^2] ]) then
            return false, "sigma_not_automorphism";
        end if;
    end for;
    // 5. (delta (x) 1 + sigma (x) delta)(R') in I_3(B')
    c3 := func< a, b, c | ((a-1)*k + (b-1))*k + c >;
    I3 := [];
    for r in [1..Nrows(Rp3)] do
        for c in [1..k] do
            v := [ Fb!0 : j in [1..k^3] ];
            for a, b in [1..k] do v[c3(a, b, c)] +:= Rp3[r, lc(a, b)]; end for;
            Append(~I3, v);
            v := [ Fb!0 : j in [1..k^3] ];
            for a, b in [1..k] do v[c3(c, a, b)] +:= Rp3[r, lc(a, b)]; end for;
            Append(~I3, v);
        end for;
    end for;
    I3m := Matrix(Fb, #I3, k^3, I3);
    for r in [1..Nrows(Rp3)] do
        v := [ Fb!0 : j in [1..k^3] ];
        for p, q in [1..k] do
            cf := Rp3[r, lc(p, q)];
            if cf eq 0 then continue; end if;
            for a, b in [1..k] do
                v[c3(a, b, q)] +:= cf * dl[p][lc(a, b)];                 // delta(v_p) v_q
                for p2 in [1..k] do
                    v[c3(p2, a, b)] +:= cf * S[p, p2] * dl[q][lc(a, b)]; // sigma(v_p) delta(v_q)
                end for;
            end for;
        end for;
        if not inRow(I3m, v) then return false, "delta_not_sigma_derivation"; end if;
    end for;
    isDelta0 := forall{a : a in [1..k] | forall{x : x in dl[a] | x eq 0}};
    // 6. B' regular of dim k (recursively)
    ok, why := CertReg(Rp3, k, L);
    return ok, Sprintf("%o[delta0=%o B'(%o):%o]", ok select "ore" else "ore_ok_B'_not_certified", isDelta0, k, why);
end function;

// ATV: 3 generators, 3 relations, B^! Frobenius with H = (1+t)^3 (standard, i.e. a
// twisted superpotential): regular iff nondegenerate, i.e. the multilinearised forms
// sum c_ik a_i b_k = M1(a) b = M2(b) a have rank M1 >= 2 and rank M2 >= 2 on all of P^2
// (the point scheme is the graph of an automorphism) -- as in dim3/pointscheme_tail.m.
function ATVNondegenerate(Rm)
    P3 := PolynomialRing(BaseRing(Rm), 3, "grevlex");
    M1 := Matrix(P3, Nrows(Rm), 3, [ [ &+[ P3 | Rm[r, (i-1)*3 + k] * P3.i : i in [1..3] ] : k in [1..3] ] : r in [1..Nrows(Rm)] ]);
    M2 := Matrix(P3, Nrows(Rm), 3, [ [ &+[ P3 | Rm[r, (i-1)*3 + k] * P3.k : k in [1..3] ] : i in [1..3] ] : r in [1..Nrows(Rm)] ]);
    d1 := Dimension(ideal< P3 | Minors(M1, 2) >); d2 := Dimension(ideal< P3 | Minors(M2, 2) >);
    return d1 le 0 and d2 le 0, Sprintf("rank<=1_loci_affine_dims=%o,%o", d1, d2);
end function;

// regularity certificate for T(V)/(R), dim V = n, R = rowspace(Rm) (independent rows):
//   n = 2, one relation sum m_ab x_a x_b with M invertible (Zhang: AS-regular of dim 2);
//   n = 3, 3 relations: A^! Frobenius (standard) and ATV nondegenerate (exact criterion);
//   else H_{A^!} = (1+t)^n and A^! Frobenius, and Koszul by a quadratic GB of A^! or of
//   a torus degeneration (Test D), or an Ore extension of a certified B' (Test O).
function CertReg(Rm, n, L)
    if n eq 2 then
        if Nrows(Rm) eq 1 and Rm[1,1]*Rm[1,4] - Rm[1,2]*Rm[1,3] ne 0 then return true, "zhang"; end if;
        return false, "dim2_singular";
    end if;
    H, frob := DualHF(Rm, n);
    if not frob then return false, Sprintf("dual_hilbert=%o_frobenius=%o", H, frob); end if;
    ok, why, H := PBWSearch(Rm, n);
    if ok then return true, "pbw " cat why; end if;
    if n eq 3 and Nrows(Rm) eq 3 then
        ok, why := ATVNondegenerate(Rm);
        return ok, (ok select "atv_nondegenerate " else "atv_DEGENERATE_not_regular ") cat why;
    end if;
    ok, whyD := DegenSearch(Rm, n, L);
    if ok then return true, "degeneration " cat whyD; end if;
    swap := [ ((j-1) mod n) * n + (j-1) div n + 1 : j in [1..n^2] ];
    Rop := Matrix(BaseRing(Rm), Nrows(Rm), n^2, [ [ Rm[r, swap[j]] : j in [1..n^2] ] : r in [1..Nrows(Rm)] ]);
    fails := [];
    for op in [false, true] do
        for i in [1..n] do
            ok, why := OreTest(op select Rop else Rm, n, i, L);
            if ok then return true, Sprintf("x%o op=%o %o", i, op, why); end if;
            Append(~fails, Sprintf("x%o%o:%o", i, op select "op" else "", why));
        end for;
    end for;
    return false, Sprintf("{%o; %o}", whyD, Join(fails, " "));
end function;

if kverdict eq "NOT_PBW" or (RunOnCertified and kverdict eq "CERTIFIED_REGULAR") then
    Rb := EchelonForm(Mg);
    Rb := Submatrix(Rb, 1, 1, NRel, D^2);
    // Test D
    okD, whyD := DegenSearch(Rb, D, LamMax);
    printf "RTEST_D %o %o %o (%.1os)\n", label, okD select "CERTIFIED" else "FAIL", whyD, Realtime(tR);
    // Test O (A and A^op)
    swap := [ ((j-1) mod D) * D + (j-1) div D + 1 : j in [1..D^2] ];
    Rop := Matrix(Ft, NRel, D^2, [ [ Rb[r, swap[j]] : j in [1..D^2] ] : r in [1..NRel] ]);
    okO := false; whyO := [];
    for op in [false, true] do
        for i in [1..D] do
            ok, why := OreTest(op select Rop else Rb, D, i, LamMax);
            Append(~whyO, Sprintf("x%o%o:%o", i, op select "op" else "", why));
            if ok then okO := true; whyO := [ Sprintf("x%o op=%o %o", i, op, why) ]; break op; end if;
        end for;
    end for;
    printf "RTEST_O %o %o %o (%.1os)\n", label, okO select "CERTIFIED" else "FAIL", Join(whyO, " "), Realtime(tR);
    rverdict := okD select "CERTIFIED_REGULAR_BY_DEGENERATION" else
                (okO select "CERTIFIED_REGULAR_BY_ORE" else "NOT_PBW_NO_CERTIFICATE");
    if kverdict eq "CERTIFIED_REGULAR" then rverdict := "CERTIFIED_REGULAR"; end if;
else
    rverdict := kverdict;
end if;
printf "RVERDICT %o %o (%.1os, total %.1os)\n", label, rverdict, Realtime(tR), Realtime(t0);
// ---- stage DOM_gen tail (2026-11-22, final1122 item 5): DOMAIN certificate at the GENERIC point (over Ft, exact).
// Appended after stageK_tail.m and stageR_tail.m (final quit removed): Mg, Ft, D, NRel, label, InitialSpace, OreTest.
// Search lam in [0..LMAX]^D; In = lowest-lam-weight parts of R (over Ft).  If In passes OreTest (A or A^op), then
// B = T(V)/(In) = B'[x_i; sigma, delta] with B' AS-regular of dim 3 (a noetherian domain [ATV90 Sect 8, ATV91 3.9]),
// so B is a noetherian domain with H_B = (1-t)^-4 and, since H_A = (1-t)^-4 generically, gr A = B: the generic A
// is a noetherian domain (filtration lemma), on the open set where the leading coefficients (DOMLC) are nonzero.
// SKEWPOLY: In = span{ x_i x_j - q_ij x_j x_i } (all six pairs, q_ij != 0).
if not assigned LMAX then LMAX := 3; end if;
tG := Realtime();
Rb := EchelonForm(Mg); Rb := Submatrix(Rb, 1, 1, NRel, D^2);
function IsSkewPoly(In, n)
    if Nrows(In) ne Binomial(n, 2) then return false; end if;
    for r in [1..Nrows(In)] do
        sup := [ j : j in [1..n^2] | In[r, j] ne 0 ];
        if #sup ne 2 then return false; end if;
        a := (sup[1]-1) div n + 1; b := (sup[1]-1) mod n + 1;
        if a eq b or sup[2] ne (b-1)*n + a then return false; end if;
    end for;
    return true;
end function;
domok := false; domwhy := ""; skew := false; ntried := 0;
seen := [];
for v in CartesianPower([0..LMAX], D) do
    lam := [ v[i] : i in [1..D] ];
    In := InitialSpace(Rb, D, lam);
    if Nrows(In) ne NRel then continue; end if;
    if exists{S : S in seen | S eq In} then continue; end if;
    Append(~seen, In); ntried +:= 1;
    if assigned SKEWONLY and not IsSkewPoly(In, D) then continue; end if;
    swap := [ ((j-1) mod D) * D + (j-1) div D + 1 : j in [1..D^2] ];
    Inop := Matrix(Ft, Nrows(In), D^2, [ [ In[r, swap[j]] : j in [1..D^2] ] : r in [1..Nrows(In)] ]);
    for i in [1..D] do
        for op in [false, true] do
            ok, why := OreTest(op select Inop else In, D, i, LamMax);
            if ok then
                domok := true; skew := IsSkewPoly(In, D);
                domwhy := Sprintf("lam=%o x%o %o %o", lam, i, op select "A^op" else "A", why);
                break v;
            end if;
        end for;
    end for;
end for;
printf "DOMGEN %o initial_spaces_tried=%o skewpoly=%o\n", label, ntried, skew;
printf "DOMGENVERDICT %o %o %o (%.1os)\n", label, domok select (skew select "NOETHERIAN_DOMAIN_BY_SKEWPOLY_DEGENERATION" else "NOETHERIAN_DOMAIN_BY_ORE_DEGENERATION") else "DOM_FAIL", domwhy, Realtime(tG);
quit;
