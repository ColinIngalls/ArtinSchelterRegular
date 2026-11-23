// qc_nakayama_experiment.m (Magma, standalone): is the Nakayama automorphism of a regular graded skew Clifford algebra
// diagonal in its x-basis?  Random examples built from the A^! side: P = k_nu[u_1..u_4] (u_i u_j = nu_ij u_j u_i),
// Q = span of 4 random P-normal quadrics (each supported on one twist class), A^! = P/(Q), A = (A^!)^!; keep those
// with H_{A^!} = (1+t)^4 and A^! Frobenius (then A is AS-regular: regular normal sequence argument, stageQC_tail.m).
// Nakayama: W4 = RVV cap VRV cap VVR (1-dim), sigma with (sigma (x) 1 (x) 1 (x) 1)(rot w) = w, rot = last factor first.
// usage: magma -b SEED:=1 NTRIALS:=200 qc_nakayama_experiment.m
if not assigned SEED then SEED := 1; end if;
if not assigned NTRIALS then NTRIALS := 200; end if;
if Type(SEED) eq MonStgElt then SEED := StringToInteger(SEED); end if;
if Type(NTRIALS) eq MonStgElt then NTRIALS := StringToInteger(NTRIALS); end if;
SetSeed(SEED);
K := Rationals(); D := 4;
w2 := func< a, b | (a-1)*D + b >;
mons := [ <a, b> : a in [1..D], b in [1..D] | a le b ];

function StdW(LMs, n, d)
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

// Hilbert series (deg <= D+1) and Frobenius of T(V*)/(rowspace Km), Km rows indexed by w2
function DualHF(Km)
    FA := FreeAlgebra(K, D);
    rels := [ &+[ FA | Km[r, w2(a, b)] * FA.a * FA.b : a, b in [1..D] | Km[r, w2(a, b)] ne 0 ] : r in [1..Nrows(Km)] ];
    GB := GroebnerBasis(rels, D+1);
    LM := [ ElementToSequence(LeadingMonomial(g)) : g in GB ];
    Bw := [ StdW(LM, D, d) : d in [0..D+1] ];
    H := [ #b : b in Bw ];
    if H ne [ Binomial(D, i) : i in [0..D] ] cat [0] then return H, false; end if;
    top := Bw[D+1][1];
    word := func< w | &*[ FA | FA.a : a in w ] >;
    coefTop := func< f | &+[ K | Coefficients(f)[k] : k in [1..#Monomials(f)] | ElementToSequence(Monomials(f)[k]) eq top ] >;
    for i in [1..D-1] do
        Pm := Matrix(K, #Bw[i+1], #Bw[D-i+1], [ [ coefTop(NormalForm(word(u) * word(v), GB)) : v in Bw[D-i+1] ] : u in Bw[i+1] ]);
        if Rank(Pm) ne #Bw[i+1] then return H, false; end if;
    end for;
    return H, true;
end function;

load "nakayama_lib.m";

Rs := [ K | 1, -1, 2, -2, 3, 1/2, -1/3 ];
stats := AssociativeArray();
for trial in [1..NTRIALS] do
    // nu: each pair from {1, -1, random}
    nuv := AssociativeArray();
    for i in [1..D-1] do for j in [i+1..D] do
        c := Random([1..3]);
        nuv[<i, j>] := c eq 1 select K!1 else (c eq 2 select K!-1 else K!Random([2..9]) * Random([1, -1]) / Random([1..5]));
    end for; end for;
    nu := func< a, b | a eq b select K!1 else (a lt b select nuv[<a, b>] else 1/nuv[<b, a>]) >;
    tw := [ [ nu(k, m[1]) * nu(k, m[2]) : k in [1..D] ] : m in mons ];
    classes := SetToSequence({ t : t in tw });
    // 4 random normal quadrics, each in one class (prefer classes with >1 monomial)
    big := [ cl : cl in classes | #[ i : i in [1..#mons] | tw[i] eq cl ] gt 1 ];
    Qrows := [];
    for k in [1..D] do
        cl := (#big gt 0 and Random([1..3]) le 2) select Random(big) else Random(classes);
        v := [ K!0 : t in [1..#mons] ];
        for i in [1..#mons] do if tw[i] eq cl then v[i] := K!Random([-5..5]); end if; end for;
        Append(~Qrows, v);
    end for;
    Qm := Matrix(K, D, #mons, Qrows);
    if Rank(Qm) lt D then continue; end if;
    // R^perp = S_mu^perp (u_i u_j - nu_ij u_j u_i, i<j) + lift of Q (u_a u_b, a <= b)
    Kp := [];
    for i in [1..D-1] do for j in [i+1..D] do
        v := [ K!0 : t in [1..D^2] ]; v[w2(i, j)] := 1; v[w2(j, i)] := -nu(i, j); Append(~Kp, v);
    end for; end for;
    for r in [1..D] do
        v := [ K!0 : t in [1..D^2] ];
        for i in [1..#mons] do v[w2(mons[i][1], mons[i][2])] +:= Qm[r, i]; end for;
        Append(~Kp, v);
    end for;
    Km := Matrix(K, #Kp, D^2, Kp);
    if Rank(Km) ne 10 then continue; end if;
    H, frob := DualHF(Km);
    if not frob then
        key := "not_regular(H_or_Frobenius)"; stats[key] := IsDefined(stats, key) select stats[key] + 1 else 1; continue;
    end if;
    Rm := KernelMatrix(Transpose(Km));        // R = (R^perp)^perp
    ok, S := Nakayama(Rm);
    if not ok then key := Sprintf("nakayama_failed_%o", S);
    else
        diag := IsDiagonal(S);
        // compare with the skew polynomial ring x_i x_j + mu_ij x_j x_i (mu_ij = nu_ij^-1), the M = 0 member
        prs := [ <i, j> : i in [1..D], j in [1..D] | i lt j ];
        R0 := Matrix(K, 6, D^2, [ [ (t eq w2(pr[1], pr[2])) select K!1 else ((t eq w2(pr[2], pr[1])) select 1/nu(pr[1], pr[2]) else K!0) : t in [1..D^2] ] : pr in prs ]);
        ok0, S0 := Nakayama(R0);
        key0 := ok0 and S eq S0 select "=skewpoly" else "!=skewpoly";
        if not (ok0 and S eq S0) and not IsDefined(stats, "shown") then stats["shown"] := 1; printf "DIFF S=%o S0=%o\n", Diagonal(S), ok0 select Diagonal(S0) else []; end if;
        key := (diag select "regular_nakayama_DIAGONAL" else "regular_nakayama_NOT_diagonal") cat key0;
        if not diag then
            printf "NOTDIAG trial %o nu=%o Q=%o\nS=%o\n", trial, [ <k, nuv[k]> : k in Keys(nuv) ], Qrows, S;
        end if;
        nonmon := #[ r : r in [1..D] | #[ x : x in Qrows[r] | x ne 0 ] gt 1 ];
        key cat:= Sprintf(" nonmonomial_quadrics=%o", nonmon);
        // sanity: in a random basis y = g x the Nakayama should NOT be diagonal (and conjugate to S)
        if not IsDefined(stats, "sanity") then
            repeat g := Matrix(K, D, D, [ Random([-3..3]) : t in [1..D^2] ]); until Determinant(g) ne 0;
            Q := g^-1;    // x = Q y: coefficient of y_c y_d = (Q^T M Q)_cd
            Rg := Matrix(K, Nrows(Rm), D^2, [ Eltseq(Transpose(Q) * Matrix(K, D, D, [ Rm[r, j] : j in [1..D^2] ]) * Q) : r in [1..Nrows(Rm)] ]);
            ok2, S2 := Nakayama(Rg);
            stats["sanity"] := 1;
            printf "SANITY random basis: nakayama ok=%o diagonal=%o charpoly_equal=%o\n", ok2, ok2 and IsDiagonal(S2),
                ok2 and CharacteristicPolynomial(S2) eq CharacteristicPolynomial(S);
        end if;
    end if;
    stats[key] := IsDefined(stats, key) select stats[key] + 1 else 1;
end for;
for k in Keys(stats) do printf "STAT %o: %o\n", k, stats[k]; end for;
quit;
