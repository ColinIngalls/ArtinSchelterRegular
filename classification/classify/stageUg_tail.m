// ---- stage Ug tail (2026-11-21): EXACT closure link with a basis change in the centraliser of eta, at the GENERIC
// point of the source family A.  Replaces the ub2 test (UBASIS computed at a random specialisation).
// Appended to the stage-C part of A + the target block (StratumB, OthersB, ...) of a ub2 job (make_stageUg.py).
// Setting: Ft = k(A) (generic point, exact), omega = A's twisted superpotential over Ft, etaF = its Nakayama.
// The centraliser of eta = prod over eigenvalues of GL(V_lambda); its blocks are the index sets with equal etaF.
// Unknowns: the entries of a block-diagonal C (identity off the repeated blocks; the diagonal torus fixes every
// target component, so off-block scalars are not needed) and an inverse u of det C.  With x_d = sum_k C[k,d] y_k,
// then a coordinate permutation pi and the Galois conjugation zeta -> zeta^k of the target, the conditions are
//   (a) eta on B's branch (independent of C: C commutes with eta);
//   (b) every coefficient of a word outside B's allowed words vanishes;
//   (c) every generator of the saturated closure ideal of the target component vanishes at (s, coefficients);
//   (d) u det C = 1.
// I = ideal of (b)-(d) in Ft[C entries, u].  I proper (1 notin I, Groebner basis over Ft) => I has a zero over the
// algebraic closure of Ft => the generic point of A, after a basis change C in GL_4(Ft-bar) commuting with eta, lies
// in the closure of the target component; since that closure is defined over K, A lies in the closure of
// GL_4 . (target family).  Verdict line: UGCONTAINED / UGRESULT.  UGPI (permutation as a sequence) and UGK (Galois
// exponent) restrict the search to the ub2 hit; unset = all pi in S_D and all k.
tT := Realtime();
Dd := D;
rotw := func< w | [w[D]] cat w[1..D-1] >;
if not assigned K1 then K1 := K; end if;
Ft2 := Ft; toFt2 := func< x | Ft!(K1!x) >;
// repeated-eigenvalue blocks of eta (generic)
blocks := []; used := {};
for i in [1..D] do
    if i in used then continue; end if;
    b := [ j : j in [1..D] | etaF[j] eq etaF[i] ]; used join:= Set(b);
    if #b gt 1 then Append(~blocks, b); end if;
end for;
nv := &+[ Integers() | #b^2 : b in blocks ];
printf "UGBLOCKS %o eta blocks %o (unknowns %o + det inverse)\n", label, blocks, nv;
PG := PolynomialRing(Ft2, nv + 1);
Cm := IdentityMatrix(PG, D); vi := 0;
for b in blocks do for r in b do for c in b do vi +:= 1; Cm[r, c] := PG.vi; end for; end for; end for;
detEq := PG.(nv + 1) * Determinant(Cm) - 1;
om2 := AssociativeArray();
for w in Keys(omega) do
    if omega[w] eq 0 then continue; end if;
    for u1, u2, u3, u4 in [1..D] do
        cf := Cm[u1, w[1]] * Cm[u2, w[2]] * Cm[u3, w[3]] * Cm[u4, w[4]];
        if cf ne 0 then
            uu := [u1, u2, u3, u4];
            if IsDefined(om2, uu) then om2[uu] +:= cf * PG!omega[w]; else om2[uu] := cf * PG!omega[w]; end if;
        end if;
    end for;
end for;
omt := AssociativeArray(); for w in Keys(om2) do if om2[w] ne 0 then omt[w] := om2[w]; end if; end for;
etat := etaF;
// closure of each target component (as in stageU_tail.m)
PRc := PolynomialRing(K, #PB + NCB);
function ClosureGens(GensB)
    mm := #PB;
    gs := []; dens := PRc!1;
    for g in GensB do
        cs, ms := CoefficientsAndMonomials(g);
        if mm eq 0 then
            nums := [ PRc!cs[i] : i in [1..#cs] ]; d := PRc!1;
        else
            dd := LCM([ Denominator(x) : x in cs ]);
            nums := [ Evaluate(Numerator(cs[i] * dd), [ PRc.j : j in [1..mm] ]) : i in [1..#cs] ];
            d := Evaluate(dd, [ PRc.j : j in [1..mm] ]);
        end if;
        Append(~gs, &+[ PRc | nums[i] * &*[ PRc | PRc.(mm + j)^Degree(ms[i], cB[j]) : j in [1..NCB] ] : i in [1..#cs] ]);
        dens *:= d;
    end for;
    J := ideal< PRc | gs >;
    J := Saturation(J, dens * &*[ PRc | PRc.j : j in [1..mm] ]);
    return Basis(J);
end function;
ClosB := [* ClosureGens(OthersB[bi][3]) : bi in [1..#OthersB] *];
// certificate data (review v20 section 6): source field and eta, target chart and saturated closure ideals
printf "UGSOURCE %o field %o\nUGSOURCE %o eta %o\n", label, Ft2, label, etaF;
printf "UGTARGET %o stratum %o N=%o E=%o P=%o words %o\n", label, StratumB, NB, EB, PB, WordsB;
for bi in [1..#OthersB] do
    printf "UGCLOSURE %o %o in K[s_1..s_%o, c_1..c_%o] (saturated by the denominators and the s_j): %o\n", label, OthersB[bi][1], #PB, NCB, ClosB[bi];
end for;
AllRotB := {};
for k in [1..NCB] do w := WordsB[k]; for st in [1..D] do Include(~AllRotB, w); w := rotw(w); end for; end for;
mB := #PB;
if mB gt 0 then
    QinvB := Transpose(Solution(Transpose(Matrix(Integers(), mB, D, PB)), IdentityMatrix(Integers(), mB)));
else
    QinvB := IdentityMatrix(Integers(), D);
end if;
sigmas := [ k : k in [1..Max(N,1)] | Gcd(k, Max(N,1)) eq 1 ];
if assigned UGK then sigmas := [ UGK ]; end if;
if Degree(K) eq 1 then sigHom := func< k, x | x >;
else sigHom := func< k, x | (hom< K -> K | z^k >)(x) >; end if;
function EquationsB(etap, omp, k, GensB)
    // returns "eta_off_stratum" or the list of equations (b), (c) in PG
    zk := toFt2(sigHom(k, zB));
    sp := [];
    if mB gt 0 then
        y := [ etap[i] / zk^EB[i] : i in [1..D] ];
        sp := [ &*[ Ft2 | y[i]^QinvB[i, j] : i in [1..D] ] : j in [1..mB] ];
    end if;
    if exists{ i : i in [1..D] | zk^EB[i] * &*[ Ft2 | sp[j]^PB[j][i] : j in [1..mB] ] ne etap[i] } then
        return "eta_off_stratum";
    end if;
    eqs := [ omp[w] : w in Keys(omp) | w notin AllRotB ];
    cp := [ IsDefined(omp, WordsB[j]) select omp[WordsB[j]] else PG!0 : j in [1..NCB] ];
    for g in GensB do
        cs, ms := CoefficientsAndMonomials(g);
        Append(~eqs, &+[ PG | PG!(toFt2(sigHom(k, cs[i])) * &*[ Ft2 | sp[j]^Degree(ms[i], PRc.j) : j in [1..mB] ])
                         * &*[ PG | cp[j]^Degree(ms[i], PRc.(mB + j)) : j in [1..NCB] ] : i in [1..#cs] ]);
    end for;
    return eqs;
end function;
perms := assigned UGPI select [ Sym(D)!UGPI ] else [ pi : pi in Sym(D) ];
hits := []; reasons := {};
for pi in perms do
    etap := [ Ft2!0 : i in [1..D] ];
    for i in [1..D] do etap[i^pi] := etat[i]; end for;
    omp := AssociativeArray();
    for w in Keys(omt) do omp[[ w[p]^pi : p in [1..D] ]] := omt[w]; end for;
    for k in sigmas do
        for bi in [1..#OthersB] do
            eqs := EquationsB(etap, omp, k, ClosB[bi]);
            if Type(eqs) eq MonStgElt then Include(~reasons, eqs); continue; end if;
            eqs := [ e : e in eqs | e ne 0 ] cat [ detEq ];
            t0 := Realtime();
            I := ideal< PG | eqs >;
            G := GroebnerBasis(I);
            proper := not (1 in I);
            printf "UGTEST %o %o pi=%o k=%o equations %o GB %o proper %o (%.1os)\n", label, OthersB[bi][1],
                [ i^pi : i in [1..D] ], k, #eqs, #G, proper, Realtime(t0);
            if proper then
                Include(~reasons, "CONTAINED");
                Append(~hits, OthersB[bi][1]);
                printf "UGCONTAINED %o %o %o pi=%o k=%o dim=%o\n", label, OthersB[bi][1], OthersB[bi][2], [ i^pi : i in [1..D] ], k,
                    Dimension(I);
                printf "UGGB %o %o %o\n", label, OthersB[bi][1], G;
            else
                Include(~reasons, "not_contained");
            end if;
        end for;
    end for;
end for;
printf "UGRESULT %o target_stratum %o hits %o reasons %o field %o (%.1os)\n", label, StratumB, Setseq(Set(hits)), reasons,
    Ft2, Realtime(tT);
printf "UGDONE %o\n", label;
quit;
