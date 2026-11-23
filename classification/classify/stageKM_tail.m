// ---- stage KM: KOSZUL certificate via the Koszul complex at one point (appended to the stage-C part of a stage-K or
// stageRC _KS job, like stageHp_tail.m; make_stageKM.sh J SEED).  For NOT_PBW candidates (A^! Frobenius with
// H = (1+t)^D at the generic point, from stage K).
// Claim: if at ONE point p of the family (every level of Ft specialised at random integers) dim W_i(p) = dim W_i(generic)
// and the Koszul complex K(A_p) = A_p (x) W_i is exact, then the generic A is Koszul (induction on the internal degree:
// ranks of the Koszul differentials are lower semicontinuous, the terms are bundles near p, A_n = coker d_2), hence
// AS-regular (Smith: Koszul + A^! Frobenius; gldim D, polynomial growth).
// Exactness at p, in ALL degrees: a monomial order (letters permuted by pi, deglex) with a finite complete GB of A_p,
// and finite complete GBs of the left submodules im d_i of A_p (x) W_{i-1} (i = 2..D), encoded as two-sided ideals of
// k<x, e_1..e_m> + (e_s x_k, e_s e_t); complete because every GB element has degree <= md and the GB was computed to
// degree KMDEG >= 2 md - 1 (all overlaps).  The leading words (KMTIP lines) determine all Hilbert series; the exactness
// identities are checked by koszul_exact.py (automaton counts, recurrence bound) -> KOSZUL_COMPLEX_EXACT.
if not assigned KMSEED then KMSEED := 1; end if;
if not assigned KMDEG then KMDEG := 11; end if;
if not assigned HPRANGE then HPRANGE := 50; end if;
tS := Realtime();
SetSeed(KMSEED);
function SpecVals(L)
    vs := [* *];
    while Type(L) eq FldFunRat do
        Append(~vs, [ BaseRing(L)!Random([1..HPRANGE]) : j in [1..Rank(L)] ]);
        L := BaseRing(L);
    end while;
    return vs, L;
end function;
vals, KK := SpecVals(Ft);
function Spec(x)
    lev := 1;
    while Type(Parent(x)) eq FldFunRat do
        d := Evaluate(Denominator(x), vals[lev]);
        error if d eq 0, "KM: specialisation hits a denominator (change KMSEED)";
        x := Evaluate(Numerator(x), vals[lev]) / d;
        lev +:= 1;
    end while;
    return KK!x;
end function;
Es :=Matrix(KK, [ [ Spec(Eg[i, j]) : j in [1..D^2] ] : i in [1..NRel] ]);
if Rank(Es) lt NRel then printf "KMVERDICT %o RANK_DROP seed=%o\n", label, KMSEED; quit; end if;
// KMM (optional D x D integer matrix): change of basis x = KMM y before everything else (Koszulity is basis-free)
if assigned KMM then Es := EchelonForm(Es * KroneckerProduct(Matrix(KK, KMM), Matrix(KK, KMM))); end if;
// KMOP: work with A^op (Koszul iff A is): reverse every word
if assigned KMOP and KMOP then Es := Matrix(KK, NRel, D^2, [ [ Es[r, ((j-1) mod D)*D + (j-1) div D + 1] : j in [1..D^2] ] : r in [1..NRel] ]); end if;
W := [* IdentityMatrix(KK, D), EchelonForm(Es) *];
for i in [3..D] do
    Wp := W[i-1];
    L := KroneckerProduct(Wp, IdentityMatrix(KK, D));
    Rr := KroneckerProduct(IdentityMatrix(KK, D), Wp);
    Append(~W, EchelonForm(BasisMatrix(RowSpace(L) meet RowSpace(Rr))));
end for;
printf "KMDUAL %o %o seed=%o\n", label, [ Nrows(W[i]) : i in [1..D] ], KMSEED;
if [ Nrows(W[i]) : i in [1..D] ] ne [ Binomial(D, i) : i in [1..D] ] then
    printf "KMVERDICT %o DUAL_WRONG_AT_POINT seed=%o\n", label, KMSEED; quit;
end if;
// w in W_i = sum_k e_k (x) c_k(w), c_k(w) in W_{i-1} (coordinates in the basis W[i-1])
function Comp(i)
    res := [];
    for r in [1..Nrows(W[i])] do
        Append(~res, [ Solution(W[i-1], Vector(KK, [ W[i][r, (k-1)*D^(i-1) + j] : j in [1..D^(i-1)] ])) : k in [1..D] ]);
    end for;
    return res;
end function;
Cs := [* [] *] cat [* Comp(i) : i in [2..D] *];
// GBs for letter order pi (x_k -> letter k^pi; letter 1 largest, e's smallest); false if one is not complete
function KMGBs(pi)
    out := [* *];
    for i in [1..D] do
        m := (i eq 1) select 0 else Nrows(W[i-1]);
        FQ := FreeAlgebra(KK, D + m);
        X := [ FQ.(k^pi) : k in [1..D] ];
        E := [ FQ.(D + s) : s in [1..m] ];
        rels := [ &+[ FQ | Es[r,j] * X[(j-1) div D + 1] * X[(j-1) mod D + 1] : j in [1..D^2] | Es[r,j] ne 0 ] : r in [1..NRel] ];
        rels cat:= [ e * FQ.k : k in [1..D+m], e in E ];
        if i ge 2 then
            C := Cs[i];
            rels cat:= [ &+[ FQ | C[r][k][s] * X[k] * E[s] : k in [1..D], s in [1..m] | C[r][k][s] ne 0 ] : r in [1..#C] ];
        end if;
        GB := GroebnerBasis(rels, KMDEG);
        md := Max([ Degree(g) : g in GB ]);
        if 2*md - 1 gt KMDEG then return false, Sprintf("i=%o maxdeg=%o", i, md), out; end if;
        Append(~out, <i, m, [ ElementToSequence(LeadingMonomial(g)) : g in GB ]>);
    end for;
    return true, "", out;
end function;
found := false;
for pi in Sym(D) do
    ok, why, out := KMGBs(pi);
    printf "KMORDER %o %o complete=%o %o (%.1os)\n", label, [ k^pi : k in [1..D] ], ok, why, Realtime(tS);
    if ok then
        for t in out do for w in t[3] do printf "KMTIP %o %o\n", t[1], w; end for; end for;
        printf "KMVERDICT %o FINITE_GB order=%o op=%o seed=%o (%.1os)\n", label, [ k^pi : k in [1..D] ], assigned KMOP and KMOP, KMSEED, Realtime(tS);
        found := true; break;
    end if;
end for;
if not found then printf "KMVERDICT %o NO_FINITE_GB seed=%o (%.1os)\n", label, KMSEED, Realtime(tS); end if;
quit;
