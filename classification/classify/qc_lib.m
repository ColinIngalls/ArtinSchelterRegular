// qc_lib.m: graded skew Clifford test as a function (same logic as stageQC_tail.m), for algebras given by a relation
// matrix Rm (NRel x D^2 over a number field, columns w2(a,b) = (a-1)D+b, independent rows).  Needs D, w2.
//   QCTest(Rm) -> verdict ("SKEW_CLIFFORD" | "MU_SYM_NOT_NORMALIZING" | "NOT_MU_SYMMETRIC" | "NOT_REGULAR_DUAL"), info
// SKEW_CLIFFORD: R in S_mu, Q = image of R^perp in P = k_nu[u] has a normalizing sequence (P-normal part, then if
// dim 3 the last quadric normal mod it) and H_{A^!} = (1+t)^D with A^! Frobenius => A AS-regular (stageQC_tail.m).

function QCStdW(LMs, n, d)
    res := [];
    for w in CartesianPower([1..n], d) do
        ws := [ w[i] : i in [1..d] ]; std := true;
        for lm in LMs do
            l := #lm; if l gt d then continue; end if;
            for st in [1..d-l+1] do if ws[st..st+l-1] eq lm then std := false; break; end if; end for;
            if not std then break; end if;
        end for;
        if std then Append(~res, ws); end if;
    end for;
    return res;
end function;

// Hilbert series (deg <= D+1) and Frobenius of T(V*)/(rowspace Km)
function QCDualHF(Km)
    KF := BaseRing(Km);
    FA := FreeAlgebra(KF, D);
    rels := [ &+[ FA | Km[r, w2(a, b)] * FA.a * FA.b : a, b in [1..D] | Km[r, w2(a, b)] ne 0 ] : r in [1..Nrows(Km)] ];
    GB := GroebnerBasis(rels, D+1);
    LM := [ ElementToSequence(LeadingMonomial(g)) : g in GB ];
    Bw := [ QCStdW(LM, D, d) : d in [0..D+1] ];
    H := [ #b : b in Bw ];
    if H ne [ Binomial(D, i) : i in [0..D] ] cat [0] then return H, false; end if;
    top := Bw[D+1][1];
    word := func< w | &*[ FA | FA.a : a in w ] >;
    coefTop := func< f | &+[ KF | Coefficients(f)[k] : k in [1..#Monomials(f)] | ElementToSequence(Monomials(f)[k]) eq top ] >;
    for i in [1..D-1] do
        Pm := Matrix(KF, #Bw[i+1], #Bw[D-i+1], [ [ coefTop(NormalForm(word(u) * word(v), GB)) : v in Bw[D-i+1] ] : u in Bw[i+1] ]);
        if Rank(Pm) ne #Bw[i+1] then return H, false; end if;
    end for;
    return H, true;
end function;

function QCTest(Rm)
    KQ := BaseRing(Rm); NRel := Nrows(Rm);
    mu := AssociativeArray(); free := []; bad := [];
    for i in [1..D-1] do for j in [i+1..D] do
        cij := [ Rm[r, w2(i, j)] : r in [1..NRel] ]; cji := [ Rm[r, w2(j, i)] : r in [1..NRel] ];
        zi := forall{x : x in cij | x eq 0}; zj := forall{x : x in cji | x eq 0};
        if zi and zj then Append(~free, <i, j>); continue; end if;
        if zi or zj or Rank(Matrix(KQ, 2, NRel, [cij, cji])) ne 1 then Append(~bad, Sprintf("%o%o", i, j)); continue; end if;
        r0 := [ r : r in [1..NRel] | cij[r] ne 0 ][1];
        mu[<i, j>] := cji[r0] / cij[r0];
    end for; end for;
    if #bad gt 0 then return "NOT_MU_SYMMETRIC", "pairs=" cat Join(bad, ","); end if;
    Hp, frobp := QCDualHF(KernelMatrix(Transpose(Rm)));
    if not (Hp eq [ Binomial(D, i) : i in [0..D] ] cat [0] and frobp) then
        return "NOT_REGULAR_DUAL", Sprintf("dualH=%o frob=%o", Hp, frobp);
    end if;
    Kq := KernelMatrix(Transpose(Rm));
    mons := [ <a, b> : a in [1..D], b in [1..D] | a le b ];
    mons3 := [ <a, b, c> : a in [1..D], b in [1..D], c in [1..D] | a le b and b le c ];
    choices := [ [] ];
    for t in [1..#free] do choices := [ c cat [x] : x in [KQ!1, KQ!-1], c in choices ]; end for;
    info := [];
    for choice in choices do
        muc := AssociativeArray();
        for k in Keys(mu) do muc[k] := mu[k]; end for;
        for t in [1..#free] do muc[free[t]] := choice[t]; end for;
        nu := func< a, b | a eq b select KQ!1 else (a lt b select 1/muc[<a, b>] else muc[<b, a>]) >;
        Qm := ZeroMatrix(KQ, Nrows(Kq), #mons);
        for r in [1..Nrows(Kq)] do for a, b in [1..D] do
            x := Kq[r, w2(a, b)]; if x eq 0 then continue; end if;
            if a le b then Qm[r, Index(mons, <a, b>)] +:= x; else Qm[r, Index(mons, <b, a>)] +:= x * nu(a, b); end if;
        end for; end for;
        Qm := EchelonForm(Qm); Qm := Submatrix(Qm, 1, 1, Rank(Qm), #mons);
        if Nrows(Qm) ne D then Append(~info, Sprintf("dim_Q=%o", Nrows(Qm))); continue; end if;
        tw := [ [ nu(k, m[1]) * nu(k, m[2]) : k in [1..D] ] : m in mons ];
        classes := { tw[i] : i in [1..#mons] };
        Nrows_ := [];
        for tv in classes do
            idx := [ i : i in [1..#mons] | tw[i] eq tv ]; comp := [ i : i in [1..#mons] | not i in idx ];
            if #comp eq 0 then Nrows_ cat:= [ Qm[r] : r in [1..Nrows(Qm)] ]; continue; end if;
            Cm := Matrix(KQ, Nrows(Qm), #comp, [ [ Qm[r, i] : i in comp ] : r in [1..Nrows(Qm)] ]);
            Kc := KernelMatrix(Cm);
            Nrows_ cat:= [ (Kc * Qm)[r] : r in [1..Nrows(Kc)] ];
        end for;
        Nm := #Nrows_ eq 0 select ZeroMatrix(KQ, 0, #mons) else EchelonForm(Matrix(KQ, #Nrows_, #mons, [ Eltseq(v) : v in Nrows_ ]));
        if Nrows(Nm) gt 0 then Nm := Submatrix(Nm, 1, 1, Rank(Nm), #mons); end if;
        SortW := function(w)
            w := [ x : x in w ]; sc := KQ!1; changed := true;
            while changed do
                changed := false;
                for k in [1..#w-1] do
                    if w[k] gt w[k+1] then sc *:= nu(w[k], w[k+1]); t := w[k]; w[k] := w[k+1]; w[k+1] := t; changed := true; end if;
                end for;
            end while;
            return sc, w;
        end function;
        Mul := function(v, i, left)
            out := [ KQ!0 : t in [1..#mons3] ];
            for m in [1..#mons] do
                if v[m] eq 0 then continue; end if;
                w := left select [ i, mons[m][1], mons[m][2] ] else [ mons[m][1], mons[m][2], i ];
                sc, ws := SortW(w);
                out[Index(mons3, <ws[1], ws[2], ws[3]>)] +:= v[m] * sc;
            end for;
            return out;
        end function;
        ok := Nrows(Nm) eq D;
        if not ok and Nrows(Nm) eq D - 1 then
            q := [ Qm[r] : r in [1..Nrows(Qm)] | Rank(VerticalJoin(Nm, Matrix(KQ, 1, #mons, Eltseq(Qm[r])))) gt Nrows(Nm) ][1];
            Jrows := [ Mul(Eltseq(Nm[r]), i, lf) : r in [1..Nrows(Nm)], i in [1..D], lf in [true, false] ];
            Jm := Matrix(KQ, #Jrows, #mons3, Jrows);
            QL := Matrix(KQ, [ Mul(Eltseq(q), i, true) : i in [1..D] ]);
            QR := Matrix(KQ, [ Mul(Eltseq(q), i, false) : i in [1..D] ]);
            rB := Rank(VerticalJoin(VerticalJoin(Jm, QL), QR));
            ok := Rank(VerticalJoin(Jm, QL)) eq rB and Rank(VerticalJoin(Jm, QR)) eq rB;
        end if;
        Append(~info, Sprintf("free=%o normal_part=%o/%o", [ Sprint(c) : c in choice ], Nrows(Nm), D));
        if ok then return "SKEW_CLIFFORD", Join(info, " "); end if;
    end for;
    return "MU_SYM_NOT_NORMALIZING", Join(info, " ");
end function;
