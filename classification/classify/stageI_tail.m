// ---- stage I tail: isomorphism / family identification / automorphism twists
// (fromClaude/isomorphism_and_families.md, sections 1-3.1).  Appended to a stage-C
// candidate job (DoHilbert := false; template's final quit removed, so the generic
// point pt over Ft, etaF, zImg, sImg, omega, dimQ are available).  The header also
// defines Others = [* <name, Gens_B> *]: every candidate component of this stratum
// (including this one), Gens_B in the same ring R.
// Strata are distinct up to S4 relabelling and Galois (strata.py), and with distinct
// eigenvalues an isomorphism is diagonal (repeated: block diagonal, connected), and
// components are torus-stable.  So families can only coincide inside one stratum,
// through a permutation pi of the generators stabilising the atom set, and/or a
// Galois conjugation sigma_k: z -> z^k (the same family over Q, a different one over C).
// CONTAINMENT TEST (A in sigma_k pi^-1 Y_B): transport the generic twisted superpotential
// omega_A: omega'[pi(w)] = omega_A[w], eta'[pi(i)] = eta_A[i]; the stratum parameters s'
// of B with z^(k E) s'^P = eta' (P has an integer right inverse: its rows extend to a
// unimodular matrix), none if eta' is not on the (conjugated) stratum; c'_j =
// omega'[Words[j]]; then all sigma_k(Gens_B) vanish at (s', c').  Equal dimension
// => the same component (Lemma 2.1).
// TWISTS (3.1): tau = diag(t) is an automorphism iff t^content(w) is constant on the
// live words.  Normalise t_D = 1 (scalars twist trivially): G = Hom(Z^(D-1)/L', G_m),
// L' = (content(w) - content(w0))[1..D-1].  Twisted superpotential (a*b = a tau(b)):
// omega^tau[w] = omega[w] t_w2^-1 t_w3^-2 t_w4^-3 (checked: lies in R^tau (x) V (x) V etc.);
// eta^tau is RECOMPUTED from omega^tau by the rotation rule
// omega[rot w] = omega[w] eta[w_D], rot w = [w_D] cat w[1..D-1], then the containment
// test.  Only twists with values in K (roots of unity of order dividing #TorsionSubgroup
// of K^*) are done here; the others go to strata with a larger N (reported).
// MODULI CHECK (1.3): rank of the Jacobian of the Lambda-monomials c^m (complete
// invariants of the torus orbit on the support) = moduli.
tI := Realtime();
Dd := D;
cont := func< w | [ #[p : p in [1..Dd] | w[p] eq i] : i in [1..Dd] ] >;
CS := { cont(Words[k]) : k in [1..NC] };
Stab := [ pi : pi in Sym(D) | { [ cont(Words[k])[i^(pi^-1)] : i in [1..D] ] : k in [1..NC] } eq CS ];
rotw := func< w | [w[D]] cat w[1..D-1] >;
AllRot := {};
for k in [1..NC] do w := Words[k]; for st in [1..D] do Include(~AllRot, w); w := rotw(w); end for; end for;
if not assigned K1 then K1 := K; end if;    // BINOMIAL: Ft is over the extension K1 of K
toFt := func< x | Ft!(K1!x) >;
sigmas := [ k : k in [1..Max(N,1)] | Gcd(k, Max(N,1)) eq 1 ];
if Degree(K) eq 1 then sigHom := func< k, x | x >;
else sigHom := func< k, x | (hom< K -> K | z^k >)(x) >; end if;
if m gt 0 then
    PM := Matrix(Integers(), m, D, P);
    Qinv := Transpose(Solution(Transpose(PM), IdentityMatrix(Integers(), m)));   // PM * Qinv = I
else
    Qinv := IdentityMatrix(Integers(), D);   // unused (m = 0), must be declared
end if;
live := [ k : k in [1..NC] | pt[k] ne 0 ];
printf "ISUPPORT %o %o\n", label, live;
printf "IETA %o %o\n", label, etaF;

// evaluate x in F = K(s) at s := sp, after sigma_k on the K-coefficients
function EvalF(x, k, sp)
    if m eq 0 then return toFt(sigHom(k, x)); end if;
    ev := func< f | &+[ Ft | toFt(sigHom(k, cs[i])) * &*[ Ft | sp[j]^Degree(ms[i], j) : j in [1..m] ] : i in [1..#cs] ]
                    where cs, ms := CoefficientsAndMonomials(f) >;
    return ev(Numerator(x)) / ev(Denominator(x));
end function;

// is the point (eta', omega') in sigma_k(Y_B)?  returns status string
function Contained(etap, omp, k, GensB)
    zk := zImg^k;
    sp := [];
    if m gt 0 then
        y := [ etap[i] / zk^E[i] : i in [1..D] ];
        sp := [ &*[ Ft | y[i]^Qinv[i, j] : i in [1..D] ] : j in [1..m] ];
    end if;
    if exists{ i : i in [1..D] | zk^E[i] * &*[ Ft | sp[j]^P[j][i] : j in [1..m] ] ne etap[i] } then
        return "eta_off_stratum";
    end if;
    if exists{ w : w in Keys(omp) | omp[w] ne 0 and w notin AllRot } then return "support_off_stratum"; end if;
    cp := [ IsDefined(omp, Words[j]) select omp[Words[j]] else Ft!0 : j in [1..NC] ];
    for g in GensB do
        cs, ms := CoefficientsAndMonomials(g);
        val := &+[ Ft | EvalF(cs[i], k, sp) * &*[ Ft | cp[j]^Degree(ms[i], c[j]) : j in [1..NC] ] : i in [1..#cs] ];
        if val ne 0 then return "not_contained"; end if;
    end for;
    return "CONTAINED";
end function;

// relabel a (eta, omega) pair by pi
function Relabel(eta0, om0, pi)
    etap := [ Ft!0 : i in [1..D] ];
    for i in [1..D] do etap[i^pi] := eta0[i]; end for;
    omp := AssociativeArray();
    for w in Keys(om0) do omp[[ w[p]^pi : p in [1..D] ]] := om0[w]; end for;
    return etap, omp;
end function;

dimsB := [ Dimension(ideal< R | t[2] >) : t in Others ];
printf "ISTAB %o stabiliser %o, galois %o, dimQ %o, others %o dims %o\n", label, [ [ i^pi : i in [1..D] ] : pi in Stab ], sigmas, dimQ,
    [ t[1] : t in Others ], dimsB;

procedure TestAll(tag, eta0, om0, ~hits)
    for bi in [1..#Others] do
        if dimsB[bi] ne dimQ then continue; end if;
        for pi in Stab do
            etap, omp := Relabel(eta0, om0, pi);
            for k in sigmas do
                st := Contained(etap, omp, k, Others[bi][2]);
                if st eq "CONTAINED" then
                    Append(~hits, Others[bi][1]);
                    printf "ISAME %o %o %o pi=%o k=%o\n", label, tag, Others[bi][1], [ i^pi : i in [1..D] ], k;
                end if;
            end for;
        end for;
    end for;
end procedure;

hits := [];
TestAll("id", etaF, omega, ~hits);
printf "IFAMILY %o matches %o (%.1os)\n", label, Setseq(Set(hits)), Realtime(tI);

// ---------- automorphism twists
Lp := [ [ cont(Words[k])[i] - cont(Words[live[1]])[i] : i in [1..D-1] ] : k in live ];
LpM := Matrix(Integers(), #Lp, D-1, &cat Lp);
SmL := SmithForm(LpM);
rL := Rank(SmL);
if rL lt D-1 then
    printf "ITWIST %o G positive-dimensional (rank L = %o)\n", label, rL;
else
    invs := [ Abs(SmL[i,i]) : i in [1..D-1] ];
    e := Lcm(invs); ordG := &*invs;
    wK := N mod 2 eq 1 select 2*N else N;          // roots of unity in K = Q(zeta_N)
    printf "ITWIST %o G finite: invariants %o, order %o (mod scalars: /gcd with 4), exponent %o, K has mu_%o\n",
        label, invs, ordG, e, wK;
    if e gt 1 and wK mod e eq 0 then
        // a primitive e-th root of unity in Ft: (-z)^(wK/e) if N odd, z^(N/e) if N even
        rootK := N mod 2 eq 1 select -zImg else zImg;
        ze := rootK^(wK div e);
        seen := {};
        for a in CartesianPower([0..e-1], D-1) do
            av := [ a[i] : i in [1..D-1] ];
            if exists{ v : v in Lp | (&+[ av[i]*v[i] : i in [1..D-1] ]) mod e ne 0 } then continue; end if;
            if forall{ x : x in av | x eq 0 } then continue; end if;
            t := [ ze^av[i] : i in [1..D-1] ] cat [ Ft!1 ];
            omt := AssociativeArray();
            for w in Keys(omega) do
                omt[w] := omega[w] / (t[w[2]] * t[w[3]]^2 * t[w[4]]^3);
            end for;
            // recompute eta from the rotation rule
            etat := [ Ft!0 : i in [1..D] ]; ok := true;
            for w in Keys(omt) do
                if omt[w] eq 0 then continue; end if;
                w2 := rotw(w);
                if not IsDefined(omt, w2) then ok := false; break; end if;
                r := omt[w2] / omt[w];
                if etat[w[D]] eq 0 then etat[w[D]] := r; elif etat[w[D]] ne r then ok := false; break; end if;
            end for;
            if not ok or exists{ x : x in etat | x eq 0 } then
                printf "ITWISTED %o t=zeta_%o^%o NOT_TWISTED_CYCLIC\n", label, e, av; continue;
            end if;
            ratio := [ etat[i] / etaF[i] : i in [1..D] ];
            hits := [];
            TestAll(Sprintf("tw%o", av), etat, omt, ~hits);
            printf "ITWISTED %o t=zeta_%o^%o eta_ratio=%o matches %o\n", label, e, av, ratio, Setseq(Set(hits));
        end for;
    end if;
end if;

// ---------- Lambda-invariants: Jacobian rank = moduli
C5 := Matrix(Integers(), #live, D+1, &cat[ cont(Words[k]) cat [1] : k in live ]);
Lam := Basis(Kernel(C5));                   // m with sum m_k (content_k, 1) = 0
invs := [ &*[ Ft | pt[live[j]]^(Integers()!v[j]) : j in [1..#live] ] : v in Lam ];
lrank := #invs eq 0 select 0 else
    Rank(Matrix(Ft, #invs, Rank(Ft), [ Derivative(invs[i], j) : j in [1..Rank(Ft)], i in [1..#invs] ]));
printf "ILAMBDA %o rank_Lambda=%o jacobian_rank_wrt_Ft_vars=%o method=%o (moduli of the fibre expected; BINOMIAL: + the s directions)\n", label, #Lam, lrank, method;
printf "IDONE %o (%.1os)\n", label, Realtime(tI);
quit;
