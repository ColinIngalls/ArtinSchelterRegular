// ---- stage QC tail: graded SKEW CLIFFORD certificate (quantum Clifford; Cassidy-Vancliff).  Appended after
// stageK_tail.m + stageR_tail.m (their final quit; removed): uses Mg, Ft, D, NRel, label, DualHF.
//
// At ONE random specialisation p (QCSEED, as in stageNE_tail.m), in the given coordinates:
//  1. R_p in S_mu = span{ x_i x_j + mu_ij x_j x_i (i<j), x_i^2 } for some mu_ij != 0: for every pair the columns
//     (r_ij, r_ji) of R_p are proportional with a nonzero ratio, or both zero (mu_ij free: tried in {1, -1}).
//  2. Then R_p^perp contains u_i u_j - mu_ij^-1 u_j u_i, so A_p^! = P/(Q), P = k_nu[u_1..u_D] skew polynomial
//     (u_i u_j = nu_ij u_j u_i, nu_ij = mu_ij^-1 for i < j), Q = image of R_p^perp in P_2 (dim D).
//     A monomial u_a u_b is normal in P with twist tau_k = nu_ka nu_kb (u_k m = tau_k m u_k); a quadric is normal
//     iff its monomials share one twist (P a domain).  If Q = sum over twists of (Q cap E_tau) (a basis of
//     P-normal quadrics), these form a normalizing sequence in any order.
//  3. H_{A_p^!} = (1+t)^D = (1-t^2)^D H_P (DualHF at p)  =>  the sequence is REGULAR: for normal q in B,
//     H_{B/qB} = (1-t^2) H_B + t^2 H_K (K = annihilator), so 0 = sum_k t^2 H_{K_k} / (1-t^2)^k, all terms >= 0.
//  4. P Koszul + regular normal sequence of quadrics => A_p^! Koszul [Shelton-Tingey; as in Cassidy-Vancliff]
//     => A_p Koszul => generic A Koszul (semicontinuity, generic H_{A^!} = (1+t)^D) => AS-regular (A^! Frobenius).
if not assigned QCSEED then QCSEED := 1; end if;
if not assigned QCRANGE then QCRANGE := 50; end if;
tQ := Realtime();
SetSeed(QCSEED);
w2 := func< a, b | (a-1)*D + b >;
function QCSpecVals(L)
    vs := [* *];
    while Type(L) eq FldFunRat do
        Append(~vs, [ BaseRing(L)!Random([1..QCRANGE]) : j in [1..Rank(L)] ]);
        L := BaseRing(L);
    end while;
    return vs, L;
end function;
qcvals, KQ := QCSpecVals(Ft);
function QCSpec(x)
    lev := 1;
    while Type(Parent(x)) eq FldFunRat do
        d := Evaluate(Denominator(x), qcvals[lev]);
        error if d eq 0, "QC: specialisation hits a denominator (change QCSEED)";
        x := Evaluate(Numerator(x), qcvals[lev]) / d;
        lev +:= 1;
    end while;
    return KQ!x;
end function;
qcverdict := "QC_FAIL"; qcwhy := [];
if not (Type(KQ) in {FldRat, FldNum, FldCyc, FldQuad}) then
    qcverdict := "QC_SKIP"; Append(~qcwhy, Sprintf("field_type_%o", Type(KQ)));
else
    RbQ := EchelonForm(Mg);
    RbQ := Submatrix(RbQ, 1, 1, NRel, D^2);
    RpQ := Matrix(KQ, NRel, D^2, [ [ QCSpec(RbQ[i, j]) : j in [1..D^2] ] : i in [1..NRel] ]);
    assert Rank(RpQ) eq NRel;
    // 1. mu-symmetry in the coordinates
    mu := AssociativeArray(); free := []; bad := [];
    for i in [1..D-1] do for j in [i+1..D] do
        cij := [ RpQ[r, w2(i, j)] : r in [1..NRel] ]; cji := [ RpQ[r, w2(j, i)] : r in [1..NRel] ];
        zi := forall{x : x in cij | x eq 0}; zj := forall{x : x in cji | x eq 0};
        if zi and zj then Append(~free, <i, j>); continue; end if;
        if zi or zj or Rank(Matrix(KQ, 2, NRel, [cij, cji])) ne 1 then Append(~bad, Sprintf("%o%o", i, j)); continue; end if;
        r0 := [ r : r in [1..NRel] | cij[r] ne 0 ][1];
        mu[<i, j>] := cji[r0] / cij[r0];
    end for; end for;
    if #bad gt 0 then
        Append(~qcwhy, "not_mu_symmetric_pairs=" cat Join(bad, ","));
    else
        Hp, frobp := DualHF(RpQ, D);
        Append(~qcwhy, Sprintf("mu_symmetric free_pairs=%o dualH_at_p=%o frob=%o", #free, Hp, frobp));
        Kq := KernelMatrix(Transpose(RpQ));            // R_p^perp, rows indexed by u_a u_b = w2(a, b)
        mons := [ <a, b> : a in [1..D], b in [1..D] | a le b ];
        found := false;
        choices := [ [] ];
        for t in [1..#free] do choices := [ c cat [x] : x in [KQ!1, KQ!-1], c in choices ]; end for;
        for choice in choices do
            muc := mu;
            for t in [1..#free] do muc[free[t]] := choice[t]; end for;
            nu := func< a, b | a eq b select KQ!1 else (a lt b select 1/muc[<a, b>] else muc[<b, a>]) >;
            // project R^perp to P_2 (basis mons): u_a u_b (a > b) = nu_ab u_b u_a
            Qm := ZeroMatrix(KQ, Nrows(Kq), #mons);
            for r in [1..Nrows(Kq)] do for a, b in [1..D] do
                x := Kq[r, w2(a, b)]; if x eq 0 then continue; end if;
                if a le b then Qm[r, Index(mons, <a, b>)] +:= x; else Qm[r, Index(mons, <b, a>)] +:= x * nu(a, b); end if;
            end for; end for;
            Qm := EchelonForm(Qm); Qm := Submatrix(Qm, 1, 1, Rank(Qm), #mons);
            if Nrows(Qm) ne D then Append(~qcwhy, Sprintf("dim_Q=%o", Nrows(Qm))); continue; end if;
            // twist classes of monomials
            tw := [ [ nu(k, m[1]) * nu(k, m[2]) : k in [1..D] ] : m in mons ];
            classes := { tw[i] : i in [1..#mons] };
            tot := 0;
            for tv in classes do
                idx := [ i : i in [1..#mons] | tw[i] eq tv ];
                // Q cap E_tau: rows of Qm combos supported on idx
                comp := [ i : i in [1..#mons] | not i in idx ];
                if #comp eq 0 then tot +:= Nrows(Qm); continue; end if;
                Cm := Matrix(KQ, Nrows(Qm), #comp, [ [ Qm[r, i] : i in comp ] : r in [1..Nrows(Qm)] ]);
                tot +:= Nrows(Qm) - Rank(Cm);
            end for;
            // the P-normal part N of Q (basis), and the step beyond it: a normalizing sequence N, then q normal in
            // B = P/(N) (degree-3 check: q B_1 = B_1 q in B_3 = P_3/(N P_1 + P_1 N); enough as B is generated in
            // degree 1), repeated while the remaining part of Q is 1-dimensional at each step.
            Nrows_ := [];
            for tv in classes do
                idx := [ i : i in [1..#mons] | tw[i] eq tv ]; comp := [ i : i in [1..#mons] | not i in idx ];
                if #comp eq 0 then Nrows_ cat:= [ Qm[r] : r in [1..Nrows(Qm)] ]; continue; end if;
                Cm := Matrix(KQ, Nrows(Qm), #comp, [ [ Qm[r, i] : i in comp ] : r in [1..Nrows(Qm)] ]);
                Kc := KernelMatrix(Cm);
                Nrows_ cat:= [ (Kc * Qm)[r] : r in [1..Nrows(Kc)] ];
            end for;
            Nm := #Nrows_ eq 0 select ZeroMatrix(KQ, 0, #mons) else Matrix(KQ, #Nrows_, #mons, [ Eltseq(v) : v in Nrows_ ]);
            mons3 := [ <a, b, c> : a in [1..D], b in [1..D], c in [1..D] | a le b and b le c ];
            // word -> (scalar, sorted word) in P: bubble sort, u_a u_b = nu_ab u_b u_a for a > b
            function SortW(w)
                w := [ x : x in w ]; sc := KQ!1; changed := true;
                while changed do
                    changed := false;
                    for k in [1..#w-1] do
                        if w[k] gt w[k+1] then sc *:= nu(w[k], w[k+1]); t := w[k]; w[k] := w[k+1]; w[k+1] := t; changed := true; end if;
                    end for;
                end while;
                return sc, w;
            end function;
            function Mul(v, i, left)            // v in P_2 (over mons) times u_i -> P_3 (over mons3)
                out := [ KQ!0 : t in [1..#mons3] ];
                for m in [1..#mons] do
                    if v[m] eq 0 then continue; end if;
                    w := left select [ i, mons[m][1], mons[m][2] ] else [ mons[m][1], mons[m][2], i ];
                    sc, ws := SortW(w);
                    out[Index(mons3, <ws[1], ws[2], ws[3]>)] +:= v[m] * sc;
                end for;
                return out;
            end function;
            stepok := Nrows(Nm) eq D;
            seqdims := [ Nrows(Nm) ];
            while not stepok and Nrows(Nm) eq D - 1 do
                // remaining quadric: a row of Qm outside N
                q := [ Qm[r] : r in [1..Nrows(Qm)] | Rank(VerticalJoin(Nm, Matrix(KQ, 1, #mons, Eltseq(Qm[r])))) gt Nrows(Nm) ][1];
                Jrows := [ Mul(Eltseq(Nm[r]), i, lf) : r in [1..Nrows(Nm)], i in [1..D], lf in [true, false] ];
                Jm := #Jrows eq 0 select ZeroMatrix(KQ, 0, #mons3) else Matrix(KQ, Jrows);
                QL := Matrix(KQ, [ Mul(Eltseq(q), i, true) : i in [1..D] ]);
                QR := Matrix(KQ, [ Mul(Eltseq(q), i, false) : i in [1..D] ]);
                rL := Rank(VerticalJoin(Jm, QL)); rR := Rank(VerticalJoin(Jm, QR)); rB := Rank(VerticalJoin(VerticalJoin(Jm, QL), QR));
                Append(~seqdims, rL eq rB and rR eq rB select D else -1);
                if rL eq rB and rR eq rB then stepok := true; end if;
                break;
            end while;
            Append(~qcwhy, Sprintf("free=%o normal_part_dim=%o/%o classes=%o seq=%o", [ Sprint(c) : c in choice ], tot, D, #classes, seqdims));
            if stepok and Hp eq [ Binomial(D, i) : i in [0..D] ] cat [0] and frobp then found := true; break; end if;
        end for;
        if found then qcverdict := "CERTIFIED_REGULAR_BY_SKEW_CLIFFORD"; end if;
    end if;
end if;
printf "QCTEST %o %o\n", label, Join(qcwhy, " | ");
printf "QCVERDICT %o %o (%.1os, total %.1os)\n", label, qcverdict, Realtime(tQ), Realtime(t0);
quit;
