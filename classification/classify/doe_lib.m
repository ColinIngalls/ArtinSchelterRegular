// doe_lib.m: double Ore extension (Zhang-Zhang) test.  Needs D = 4, w2, and r_lib.m (InitialSpace, CertReg).
// For U = span(x_i, x_j) (W = the other two coordinates; U and W Nakayama-stable when the Nakayama is diagonal):
//  shape of A = B_P[y1, y2; sigma, delta, tau], B = k<U>/(r_B):
//    nB = dim R cap U(x)U (= 1 for a double extension), B Zhang-regular (r_B = sum m_ab u_a u_b with det m != 0),
//    right: V U in U V in A_2 (y u = sigma(u) y + delta(u)); left: U V in V U;
//  certificate: in_lam(R), lam = 1 on W, 0 on U (kills delta and tau: the trimmed extension B_P[y1, y2; sigma]),
//    certified by CertReg (Ore in y2 over B[y1; sigma1] with ATV in dim 3, or PBW / degeneration); then A is Koszul by
//    the Test D lemma, and AS-regular with A^! Frobenius (stage K).
function DOETest(Rm, L)
    KQ := BaseRing(Rm); NRel := Nrows(Rm);
    Kq := KernelMatrix(Transpose(Rm));              // pi(e_a e_b) = column w2(a, b) of Kq
    piv := func< a, b | [ Kq[q, w2(a, b)] : q in [1..Nrows(Kq)] ] >;
    out := []; cert := false; shape := false;
    for pr in [ <i, j> : i in [1..D], j in [1..D] | i lt j ] do
        U := [ pr[1], pr[2] ]; W := [ k : k in [1..D] | not k in U ];
        uu := [ w2(a, b) : a in U, b in U ];
        comp := [ t : t in [1..D^2] | not t in uu ];
        Kc := KernelMatrix(Matrix(KQ, NRel, #comp, [ [ Rm[r, t] : t in comp ] : r in [1..NRel] ]));
        nB := Nrows(Kc);
        zh := false;
        if nB eq 1 then
            rb := Kc * Rm;
            zh := rb[1, w2(U[1], U[1])] * rb[1, w2(U[2], U[2])] - rb[1, w2(U[1], U[2])] * rb[1, w2(U[2], U[1])] ne 0;
        end if;
        UV := Matrix(KQ, [ piv(a, b) : a in U, b in [1..D] ]);
        VU := Matrix(KQ, [ piv(b, a) : a in U, b in [1..D] ]);
        rUV := Rank(UV); rVU := Rank(VU); rJ := Rank(VerticalJoin(UV, VU));
        right := rJ eq rUV; left := rJ eq rVU;
        lam := [ k in W select 1 else 0 : k in [1..D] ];
        In := InitialSpace(Rm, D, lam);
        ok, why := CertReg(In, D, L);
        isshape := nB eq 1 and zh and (right or left);
        // Zhang-Zhang normal form y2 y1 = p12 y1 y2 + p11 y1^2 (+ tau): rotate W so that y2 is isotropic for the
        // W(x)W part of the limit (over a quadratic extension if needed), then CertReg again (Ore in y2).
        if not ok and isshape then
            ww := [ w2(a, b) : a in W, b in W ];
            Kw := KernelMatrix(Matrix(KQ, Nrows(In), D^2 - 4, [ [ In[r, t] : t in [1..D^2] | not t in ww ] : r in [1..Nrows(In)] ]));
            if Nrows(Kw) ge 1 then
                qrow := (Kw * In)[1];
                q11 := qrow[w2(W[1], W[1])]; q22 := qrow[w2(W[2], W[2])]; q12 := qrow[w2(W[1], W[2])] + qrow[w2(W[2], W[1])];
                PX<T> := PolynomialRing(KQ);
                // y2 = W1 + T W2 (or W2 if q22 = 0): q11 + q12 T + q22 T^2 = 0
                vs := [];
                if q11 eq 0 then vs := [ <KQ, [ KQ!1, KQ!0 ]> ];
                else
                    f := q22 + q12 * T + q11 * T^2;          // y2 = T W1 + W2
                    if f eq 0 or Degree(f) le 0 then vs := [];
                    else
                        for fa in Factorization(f) do
                            if Degree(fa[1]) eq 1 then vs cat:= [ <KQ, [ -Coefficient(fa[1], 0) / Coefficient(fa[1], 1), KQ!1 ]> ];
                            else KE := ext< KQ | fa[1] >; vs cat:= [ <KE, [ KE.1, KE!1 ]> ]; end if;
                        end for;
                    end if;
                end if;
                for v in vs do
                    KE := v[1];
                    // new basis: y_U = coordinates U, y1 = the W coordinate not used, y2 = v
                    other := v[2][1] eq 0 select W[1] else W[2];
                    Pm := ZeroMatrix(KE, D, D);             // rows = new basis vectors in x-coordinates, order U[1],U[2],other,y2
                    Pm[1, U[1]] := 1; Pm[2, U[2]] := 1; Pm[3, other] := 1; Pm[4, W[1]] := v[2][1]; Pm[4, W[2]] := v[2][2];
                    if Determinant(Pm) eq 0 then continue; end if;
                    Qm := Pm^-1;
                    InE := ChangeRing(In, KE);
                    InT := Matrix(KE, Nrows(InE), D^2, [ Eltseq(Transpose(Qm) * Matrix(KE, D, D, [ InE[r, j] : j in [1..D^2] ]) * Qm) : r in [1..Nrows(InE)] ]);
                    InT := EchelonForm(InT); InT := Submatrix(InT, 1, 1, Rank(InT), D^2);
                    ok, why := CertReg(InT, D, L);
                    why := Sprintf("rotW(deg %o) ", Degree(KE, KQ)) cat why;
                    if ok then break; end if;
                end for;
            end if;
        end if;
        shape := shape or isshape;
        Append(~out, Sprintf("U=%o%o nB=%o zhang=%o right=%o left=%o dimUV=%o -> %o %o", U[1], U[2], nB, zh, right, left, rUV,
            ok select "CERT" else "fail", ok select why else (isshape select why else Substring(why, 1, 60))));
        if ok then cert := true; break; end if;
    end for;
    return cert, shape, out;
end function;
