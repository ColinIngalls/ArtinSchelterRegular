// Hochschild cohomology of the Beilinson algebra  nabla A = nabla_{D-1} A  (D = 4: the quiver
// 0 -> 1 -> 2 -> 3 with V arrows between consecutive vertices, relations R at positions 0 and 1),
// and the maps  HH^2(A)_0 -> HH^2(nabla A)  and  KS: T_p B -> HH^2(nabla A)  (Chandrashekar Iyer's
// thesis, ch. 4, for n = 2; here at the level of Koszul cochains).
// nabla A is Koszul (A is), so HH*(nabla A) = H*(Hom_{S-S}(K., nabla A)), S = k^D (vertices):
//   C^0 = sum_i e_i A_0 e_i = k^4,          C^1 = Hom(V, A_1)^3 (arrow layers 0,1,2),
//   C^2 = Hom(R, A_2)^2 (positions 0,1),     C^3 = Hom(W_3, A_3), W_3 = R(x)V cap V(x)R,
// dims 4, 48, 120, 80 (so chi = -4 is forced).  Differentials (w = sum_a x_a (x) w'_a
// = sum_c w''_c (x) x_c):
//   (d0 l)_i       = (l_{i+1} - l_i) id,
//   (d1 f)_i(r)    = sum r_ab ( x_a f_{i+1}(x_b) + f_i(x_a) x_b ),
//   (d2 g)(w)      = sum_a x_a g_1(w'_a) - sum_c g_0(w''_c) x_c.
// HH^2(A)_0 is the same complex for A (one copy of everything): the diagonal map
// phi -> (phi, phi) is the natural map HH^2(A)_0 -> HH^2(nabla A), and a family with relation
// basis r_i(tau) maps tau -> (d r_i / d tau, same) (KS of the nabla family).  The gauge
// f = (f_0, f_1, f_2) is GL(V)^3 acting on the three arrow layers independently, so Zhang
// twists (R -> (1 (x) tau) R) die in HH^2(nabla A).
// Coordinates: V(x)V index (a-1)D + b, V^3 index ((a-1)D + (b-1))D + c; a cochain value
// in A_n is stored in quotient coordinates v -> v * Qn (Qn: kernel of Qn^T = I_n).

function NablaData(rr)
    // rr: NRel x D^2 matrix of independent relations over a field
    Fb := BaseRing(rr); Dn := Isqrt(Ncols(rr)); nr := Nrows(rr);
    w2 := func< a, b | (a-1)*Dn + b >;
    w3 := func< a, b, c | ((a-1)*Dn + (b-1))*Dn + c >;
    Q2 := Transpose(KernelMatrix(Transpose(rr)));          // D^2 x dimA2, kernel(v -> v Q2) = R
    d2A := Ncols(Q2);
    S2 := Solution(Q2, IdentityMatrix(Fb, d2A));           // dimA2 x D^2, S2 * Q2 = I (a section)
    RV := ZeroMatrix(Fb, nr*Dn, Dn^3); VR := ZeroMatrix(Fb, nr*Dn, Dn^3);
    row := 0;
    for j in [1..nr] do for c in [1..Dn] do
        row +:= 1;
        for a, b in [1..Dn] do
            RV[row, w3(a, b, c)] +:= rr[j, w2(a, b)];
            VR[row, w3(c, a, b)] +:= rr[j, w2(a, b)];
        end for;
    end for; end for;
    I3 := VerticalJoin(RV, VR);
    Q3 := Transpose(KernelMatrix(Transpose(I3)));          // D^3 x dimA3
    W3 := Basis(RowSpace(RV) meet RowSpace(VR));
    return rec< recformat< Fb, Dn, nr, Q2, S2, Q3, W3, w2, w3 > |
                Fb := Fb, Dn := Dn, nr := nr, Q2 := Q2, S2 := S2, Q3 := Q3, W3 := W3, w2 := w2, w3 := w3 >;
end function;

// the three differentials as matrices acting on row vectors
function NablaDiffs(rr, X)
    Fb := X`Fb; Dn := X`Dn; nr := X`nr; w2 := X`w2; w3 := X`w3;
    d2A := Ncols(X`Q2); d3A := Ncols(X`Q3); nW := #X`W3;
    i1 := func< i, c, b | i*Dn^2 + (c-1)*Dn + b >;          // C^1: layer i = 0,1,2, f(x_b) = sum_c F[c,b] x_c
    i2 := func< i, j, t | i*nr*d2A + (j-1)*d2A + t >;        // C^2: position i = 0,1
    i3 := func< k, t | (k-1)*d3A + t >;
    D0 := ZeroMatrix(Fb, Dn, 3*Dn^2);
    for v in [1..Dn] do          // vertices 0..3 -> index v = 1..4
        for i in [0..2] do
            s := (v eq i + 2 select 1 else 0) - (v eq i + 1 select 1 else 0);
            if s ne 0 then for a in [1..Dn] do D0[v, i1(i, a, a)] +:= s; end for; end if;
        end for;
    end for;
    D1 := ZeroMatrix(Fb, 3*Dn^2, 2*nr*d2A);
    for i0 in [0..2] do for c in [1..Dn] do for b in [1..Dn] do
        for i in [0, 1] do
            if i0 ne i and i0 ne i + 1 then continue; end if;
            for j in [1..nr] do
                u := ZeroMatrix(Fb, 1, Dn^2);
                if i0 eq i + 1 then for a in [1..Dn] do u[1, w2(a, c)] +:= rr[j, w2(a, b)]; end for; end if;
                if i0 eq i then for b2 in [1..Dn] do u[1, w2(c, b2)] +:= rr[j, w2(b, b2)]; end for; end if;
                q := u * X`Q2;
                for t in [1..d2A] do D1[i1(i0, c, b), i2(i, j, t)] +:= q[1, t]; end for;
            end for;
        end for;
    end for; end for; end for;
    // decompositions of the W_3 basis: w'_a = w[a,*,*], w''_c = w[*,*,c], in the R basis
    lamL := []; lamR := [];
    for k in [1..nW] do
        w := X`W3[k];
        Append(~lamL, [ Solution(rr, Vector(Fb, [ w[w3(a, (jj-1) div Dn + 1, (jj-1) mod Dn + 1)] : jj in [1..Dn^2] ])) : a in [1..Dn] ]);
        Append(~lamR, [ Solution(rr, Vector(Fb, [ w[w3((jj-1) div Dn + 1, (jj-1) mod Dn + 1, c)] : jj in [1..Dn^2] ])) : c in [1..Dn] ]);
    end for;
    D2 := ZeroMatrix(Fb, 2*nr*d2A, nW*d3A);
    for i0 in [0, 1] do for j in [1..nr] do for t in [1..d2A] do
        l := X`S2[t];                                        // lift of the basis vector e_t of A_2
        for k in [1..nW] do
            u := ZeroMatrix(Fb, 1, Dn^3);
            if i0 eq 1 then
                for a in [1..Dn] do
                    cf := lamL[k][a][j];
                    if cf ne 0 then for b, c in [1..Dn] do u[1, w3(a, b, c)] +:= cf * l[w2(b, c)]; end for; end if;
                end for;
            else
                for c in [1..Dn] do
                    cf := lamR[k][c][j];
                    if cf ne 0 then for a, b in [1..Dn] do u[1, w3(a, b, c)] -:= cf * l[w2(a, b)]; end for; end if;
                end for;
            end if;
            q := u * X`Q3;
            for s in [1..d3A] do D2[i2(i0, j, t), i3(k, s)] +:= q[1, s]; end for;
        end for;
    end for; end for; end for;
    return D0, D1, D2;
end function;

// HH^0..3(nabla A), dim HH^2(A)_0, rank of HH^2(A)_0 -> HH^2(nabla A), and for a list of
// tangent vectors (each a sequence of NRel derivative rows d r_j / d tau in V(x)V) the ranks
// of KS into HH^2(A)_0 and into HH^2(nabla A).
function NablaHH(rr, dRs)
    X := NablaData(rr);
    Fb := X`Fb; nr := X`nr; d2A := Ncols(X`Q2); Dn := X`Dn;
    D0, D1, D2 := NablaDiffs(rr, X);
    assert IsZero(D0 * D1) and IsZero(D1 * D2);
    r0 := Rank(D0); r1 := Rank(D1); r2 := Rank(D2);
    h := [ Nrows(D0) - r0, Nrows(D1) - r1 - r0, Nrows(D2) - r2 - r1, Ncols(D2) - r2 ];
    // diagonal map Hom(R, A_2) -> C^2
    Dg := HorizontalJoin(IdentityMatrix(Fb, nr*d2A), IdentityMatrix(Fb, nr*d2A));
    ZA := KernelMatrix(Dg * D2);                                    // cocycles of A (degree 0)
    Dsum := Submatrix(D1, 1, 1, Dn^2, 2*nr*d2A) + Submatrix(D1, Dn^2 + 1, 1, Dn^2, 2*nr*d2A)
            + Submatrix(D1, 2*Dn^2 + 1, 1, Dn^2, 2*nr*d2A);           // f_0 = f_1 = f_2
    BA := Submatrix(Dsum, 1, 1, Dn^2, nr*d2A);                      // = d1 of A's own complex
    rBA := Rank(BA);
    hA := Nrows(ZA) - rBA;
    img := Nrows(ZA) eq 0 select 0 else Rank(VerticalJoin(D1, ZA * Dg)) - r1;
    ksA := 0; ksN := 0;
    if #dRs gt 0 then
        KSv := Matrix(Fb, #dRs, nr*d2A, [ &cat[ Eltseq(Matrix(Fb, 1, Dn^2, dR[j]) * X`Q2) : j in [1..nr] ] : dR in dRs ]);
        assert IsZero(KSv * Dg * D2);                               // tangent vectors are cocycles
        ksA := Rank(VerticalJoin(BA, KSv)) - rBA;
        ksN := Rank(VerticalJoin(D1, KSv * Dg)) - r1;
    end if;
    return h, hA, img, ksA, ksN;
end function;
