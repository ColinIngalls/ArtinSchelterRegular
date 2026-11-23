// ---- stage T tail: continuous automorphism twists across strata (isomorphism_and_families.md 3.1).
// Appended to a stage-C candidate job of family A (template's quit removed; the header
// was rewritten over K = Q(zeta_L), L = lcm(N_A, N_B), so zeta_{N_B} = z^(L/N_B) is in K),
// after a generated block defining the target stratum B: NB, EB, PB, WordsB, NCB, rings
// FB, RB<[cB]>, zB, and OthersB = [* <name, verdict, Gens in RB> *] (all stage-C components of B).
// The identity component of the diagonal automorphism group of A (mod scalars, t_D = 1) is
// the torus {t : t^v = 1, v in L'}, L' = (content(w) - content(w0))[1..D-1] over live w;
// with a Z-basis b_1..b_r of the (saturated) kernel, the generic element is t_i = prod_j u_j^b_j[i]
// over Ft2 = Ft(u_1..u_r).  Twisted superpotential omega^t[w] = omega[w] t_w2^-1 t_w3^-2 t_w4^-3,
// eta^t recomputed by the rotation rule.  Containment of this generic point of Y_A^G in
// sigma_k pi^-1 (component of B), exactly as in stage I.  A hit in a CANDIDATE component:
// A is (up to twist) a subfamily of that family.  A hit in a DEAD component only: a regular
// subfamily of a generically non-regular component (a special locus the pipeline skips).
tT := Realtime();
Dd := D;
cont := func< w | [ #[p : p in [1..Dd] | w[p] eq i] : i in [1..Dd] ] >;
rotw := func< w | [w[D]] cat w[1..D-1] >;
live := [ k : k in [1..NC] | pt[k] ne 0 ];
Lp := [ [ cont(Words[k])[i] - cont(Words[live[1]])[i] : i in [1..D-1] ] : k in live ];
LpM := Matrix(Integers(), #Lp, D-1, &cat Lp);
Bas := Basis(Kernel(Transpose(LpM)));
r := #Bas;
printf "TTORUS %o dim %o basis %o\n", label, r, Bas;
if r eq 0 then printf "TDONE %o no continuous twists\n", label; quit; end if;
Ft2 := RationalFunctionField(Ft, r);
if not assigned K1 then K1 := K; end if;
toFt2 := func< x | Ft2!(Ft!(K1!x)) >;
t := [ &*[ Ft2 | Ft2.j^(Integers()!Bas[j][i]) : j in [1..r] ] : i in [1..D-1] ] cat [ Ft2!1 ];
omt := AssociativeArray();
for w in Keys(omega) do omt[w] := Ft2!omega[w] / (t[w[2]] * t[w[3]]^2 * t[w[4]]^3); end for;
etat := [ Ft2!0 : i in [1..D] ];
for w in Keys(omt) do
    if omt[w] eq 0 then continue; end if;
    rr := omt[rotw(w)] / omt[w];
    if etat[w[D]] eq 0 then etat[w[D]] := rr; else assert etat[w[D]] eq rr; end if;
end for;
assert forall{ x : x in etat | x ne 0 };

AllRotB := {};
for k in [1..NCB] do w := WordsB[k]; for st in [1..D] do Include(~AllRotB, w); w := rotw(w); end for; end for;
mB := #PB;
if mB gt 0 then
    QinvB := Transpose(Solution(Transpose(Matrix(Integers(), mB, D, PB)), IdentityMatrix(Integers(), mB)));
else
    QinvB := IdentityMatrix(Integers(), D);
end if;
sigmas := [ k : k in [1..Max(N,1)] | Gcd(k, Max(N,1)) eq 1 ];
if Degree(K) eq 1 then sigHom := func< k, x | x >;
else sigHom := func< k, x | (hom< K -> K | z^k >)(x) >; end if;

function EvalFB(x, k, sp)
    if mB eq 0 then return toFt2(sigHom(k, x)); end if;
    ev := func< f | &+[ Ft2 | toFt2(sigHom(k, cs[i])) * &*[ Ft2 | sp[j]^Degree(ms[i], j) : j in [1..mB] ] : i in [1..#cs] ]
                    where cs, ms := CoefficientsAndMonomials(f) >;
    return ev(Numerator(x)) / ev(Denominator(x));
end function;

function ContainedB(etap, omp, k, GensB)
    zk := toFt2(sigHom(k, zB));
    sp := [];
    if mB gt 0 then
        y := [ etap[i] / zk^EB[i] : i in [1..D] ];
        sp := [ &*[ Ft2 | y[i]^QinvB[i, j] : i in [1..D] ] : j in [1..mB] ];
    end if;
    if exists{ i : i in [1..D] | zk^EB[i] * &*[ Ft2 | sp[j]^PB[j][i] : j in [1..mB] ] ne etap[i] } then
        return "eta_off_stratum";
    end if;
    if exists{ w : w in Keys(omp) | omp[w] ne 0 and w notin AllRotB } then return "support_off_stratum"; end if;
    cp := [ IsDefined(omp, WordsB[j]) select omp[WordsB[j]] else Ft2!0 : j in [1..NCB] ];
    for g in GensB do
        cs, ms := CoefficientsAndMonomials(g);
        val := &+[ Ft2 | EvalFB(cs[i], k, sp) * &*[ Ft2 | cp[j]^Degree(ms[i], cB[j]) : j in [1..NCB] ] : i in [1..#cs] ];
        if val ne 0 then return "not_contained"; end if;
    end for;
    return "CONTAINED";
end function;

hits := []; reasons := {};
for pi in Sym(D) do
    etap := [ Ft2!0 : i in [1..D] ];
    for i in [1..D] do etap[i^pi] := etat[i]; end for;
    omp := AssociativeArray();
    for w in Keys(omt) do omp[[ w[p]^pi : p in [1..D] ]] := omt[w]; end for;
    if exists{ w : w in Keys(omp) | omp[w] ne 0 and w notin AllRotB } then Include(~reasons, "support"); continue; end if;
    for k in sigmas do
        for bi in [1..#OthersB] do
            st := ContainedB(etap, omp, k, OthersB[bi][3]);
            Include(~reasons, st);
            if st eq "CONTAINED" then
                Append(~hits, OthersB[bi][1] cat ":" cat OthersB[bi][2]);
                printf "TCONTAINED %o %o %o pi=%o k=%o\n", label, OthersB[bi][1], OthersB[bi][2], [ i^pi : i in [1..D] ], k;
            end if;
        end for;
    end for;
end for;
printf "TRESULT %o target_stratum %o hits %o reasons %o (%.1os)\n", label, StratumB, Setseq(Set(hits)), reasons, Realtime(tT);
printf "TDONE %o\n", label;
quit;
