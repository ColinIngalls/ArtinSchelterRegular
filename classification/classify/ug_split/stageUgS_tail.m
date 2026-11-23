// ---- stage UgS tail (2026-11-22): the Ug closure test (stageUg_tail.m) against the TORSION-SPLIT pieces of stratum
// 112 (st112_222_8g1/8g2 = F83/F84, 10g1/10g2), which live over Q(i)(u) with eta = (u^2, u^-2, -1, -1).  The source
// (st120_222_30, generic point over Ft = Q(zeta_6)(p)) and the targets meet over L = Q(w), w = zeta_12:
// zeta_6 -> w^2 (fixed; the other embedding is covered by Galois symmetry), i -> w^3 or w^9 (both target
// conjugations), u -> each root of u^2 = eta_1 in L.  Unknowns, equations and verdict exactly as in stageUg_tail.m:
// block-diagonal C in the centraliser of eta (block {3,4}), u_det * det C = 1, all pi in S_4; equations = coefficients
// of words outside the target's allowed words + the saturated closure ideal of the target component at (u, coeffs).
// I proper (1 notin I, Groebner basis over Ft_L) => the generic point of A lies in the closure of GL_4 . (target).
tT := Realtime();
L<w> := CyclotomicField(12);
embK := hom< K -> L | w^2 >;
assert MinimalPolynomial(K.1) eq MinimalPolynomial(w^2);
KB := BaseRing(Ft);                       // K, or a relative extension K1 of K (e.g. K(sqrt z)) for some families
if KB cmpeq K then emb := embK;
else
    fL := Polynomial([ embK(cc) : cc in Eltseq(DefiningPolynomial(KB)) ]);
    rtL := Roots(fL); error if #rtL eq 0, "UgS: source field does not embed in L";
    emb := hom< KB -> L | embK, rtL[1][1] >;    // other roots: Galois-conjugate, covered by the two choices of i
    printf "UGSFIELD %o source field %o -> L, generator -> %o\n", label, KB, rtL[1][1];
end if;
FL := RationalFunctionField(L, Rank(Ft));
function PolL(f)
    cs, ms := CoefficientsAndMonomials(f);
    PR := PolynomialRing(L, Rank(Parent(f)));
    return &+[ PR | emb(cs[i]) * &*[ PR | PR.j^Degree(ms[i], j) : j in [1..Rank(PR)] ] : i in [1..#cs] ];
end function;
ToL := func< x | FL!PolL(Numerator(Ft!x)) / FL!PolL(Denominator(Ft!x)) >;
etaL := [ ToL(etaF[i]) : i in [1..D] ];
printf "UGSSOURCE %o eta over L = %o\n", label, etaL;
blocks := []; used := {};
for i in [1..D] do
    if i in used then continue; end if;
    b := [ j : j in [1..D] | etaL[j] eq etaL[i] ]; used join:= Set(b);
    if #b gt 1 then Append(~blocks, b); end if;
end for;
nv := &+[ Integers() | #b^2 : b in blocks ];
printf "UGSBLOCKS %o %o\n", label, blocks;
PG := PolynomialRing(FL, nv + 1);
Cm := IdentityMatrix(PG, D); vi := 0;
for b in blocks do for r in b do for c0 in b do vi +:= 1; Cm[r, c0] := PG.vi; end for; end for; end for;
detEq := PG.(nv + 1) * Determinant(Cm) - 1;
omt := AssociativeArray();
for wd in Keys(omega) do
    if omega[wd] eq 0 then continue; end if;
    cw := PG!ToL(omega[wd]);
    for u1, u2, u3, u4 in [1..D] do
        cf := Cm[u1, wd[1]] * Cm[u2, wd[2]] * Cm[u3, wd[3]] * Cm[u4, wd[4]];
        if cf ne 0 then
            uu := [u1, u2, u3, u4];
            if IsDefined(omt, uu) then omt[uu] +:= cf * cw; else omt[uu] := cf * cw; end if;
        end if;
    end for;
end for;
for k in Keys(omt) do if omt[k] eq 0 then Remove(~omt, k); end if; end for;
// targets
KT<zT> := CyclotomicField(4);
FT<sT> := RationalFunctionField(KT);
RT<[cT]> := PolynomialRing(FT, 17);
WordsT := [[3, 4, 3, 4],[3, 4, 4, 4],[3, 3, 4, 4],[3, 3, 3, 4],[1, 2, 1, 2],[1, 2, 4, 4],[1, 4, 2, 4],[1, 4, 4, 2],[1, 2, 3, 4],[1, 2, 4, 3],[1, 3, 2, 4],[1, 3, 4, 2],[1, 4, 2, 3],[1, 4, 3, 2],[1, 2, 3, 3],[1, 3, 2, 3],[1, 3, 3, 2]];
ET := [0, 0, 2, 2]; PT := [2, -2, 0, 0];
%TARGETS%
PRc := PolynomialRing(KT, 1 + 17);
function ClosureGens(GensB)
    gs := []; dens := PRc!1;
    for g in GensB do
        cs, ms := CoefficientsAndMonomials(g);
        dd := LCM([ Denominator(x) : x in cs ]);
        nums := [ Evaluate(Numerator(cs[i] * dd), PRc.1) : i in [1..#cs] ];
        Append(~gs, &+[ PRc | nums[i] * &*[ PRc | PRc.(1 + j)^Degree(ms[i], cT[j]) : j in [1..17] ] : i in [1..#cs] ]);
        dens *:= Evaluate(dd, PRc.1);
    end for;
    J := Saturation(ideal< PRc | gs >, dens * PRc.1);
    return Basis(J);
end function;
Clos := [* ClosureGens(T[2]) : T in TargetsT *];
for bi in [1..#TargetsT] do printf "UGSCLOSURE %o %o %o\n", label, TargetsT[bi][1], Clos[bi]; end for;
rotw := func< x | [x[D]] cat x[1..D-1] >;
AllRot := {};
for wd in WordsT do x := wd; for st in [1..D] do Include(~AllRot, x); x := rotw(x); end for; end for;
hits := []; reasons := {};
for pi in Sym(D) do
    etap := [ FL!0 : i in [1..D] ];
    for i in [1..D] do etap[i^pi] := etaL[i]; end for;
    omp := AssociativeArray();
    for wd in Keys(omt) do omp[[ wd[p]^pi : p in [1..D] ]] := omt[wd]; end for;
    for ie in [3, 9] do
        iL := w^ie; conj := hom< KT -> L | iL >;
        if exists{ i : i in [1..D] | etap[i] ne FL!(iL^ET[i]) * (i le 2 select etap[i] / FL!(iL^ET[i]) else 1) } then ; end if;
        // eta on the branch: eta = (u^2, u^-2, iL^2, iL^2) for some u in L
        if not (etap[3] eq FL!(iL^2) and etap[4] eq FL!(iL^2) and etap[1] * etap[2] eq 1 and etap[1] in L) then
            Include(~reasons, "eta_off_branch"); continue;
        end if;
        rts := [ r[1] : r in Roots(PolynomialRing(L)![ -L!etap[1], 0, 1 ]) ];
        if #rts eq 0 then Include(~reasons, "no_root_u"); continue; end if;
        cp := [ IsDefined(omp, WordsT[j]) select omp[WordsT[j]] else PG!0 : j in [1..17] ];
        eqs0 := [ omp[wd] : wd in Keys(omp) | wd notin AllRot ];
        for uL in rts do
            for bi in [1..#TargetsT] do
                eqs := eqs0;
                for g in Clos[bi] do
                    cs, ms := CoefficientsAndMonomials(g);
                    Append(~eqs, &+[ PG | PG!(conj(cs[i]) * uL^Degree(ms[i], PRc.1)) * &*[ PG | cp[j]^Degree(ms[i], PRc.(1 + j)) : j in [1..17] ] : i in [1..#cs] ]);
                end for;
                eqs := [ e : e in eqs | e ne 0 ] cat [ detEq ];
                t0 := Realtime();
                I := ideal< PG | eqs >;
                G := GroebnerBasis(I);
                proper := not (1 in I);
                printf "UGSTEST %o %o pi=%o i->w^%o u=%o equations %o GB %o proper %o (%.1os)\n", label, TargetsT[bi][1],
                    [ i^pi : i in [1..D] ], ie, uL, #eqs, #G, proper, Realtime(t0);
                if proper then
                    Append(~hits, TargetsT[bi][1]); Include(~reasons, "CONTAINED");
                    printf "UGSCONTAINED %o %o pi=%o i->w^%o u=%o dim=%o\nUGSGB %o %o %o\n", label, TargetsT[bi][1], [ i^pi : i in [1..D] ], ie, uL, Dimension(I), label, TargetsT[bi][1], G;
                else Include(~reasons, "not_contained"); end if;
            end for;
        end for;
    end for;
end for;
printf "UGSRESULT %o hits %o reasons %o (%.1os)\nUGSDONE %o\n", label, Setseq(Set(hits)), reasons, Realtime(tT), label;
quit;
