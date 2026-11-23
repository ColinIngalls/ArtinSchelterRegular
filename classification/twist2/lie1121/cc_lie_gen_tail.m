// cc_lie_gen_tail.m (2026-11-22, v29 review item 4): GENERIC version of cc_lie_tail.m.  Appended after the REL lines of
// a stage-C script (header gives MM, NU0 as for cc_lie_tail.m).  Instead of a random specialisation of the free
// parameters, everything is computed over F1 = K0(t_1..t_nv): the field of the generic point with the stratum
// parameters s set to 1 (the torsion point, as in cc_lie_tail.m; a twist of the generic member) and the free parameters
// kept as indeterminates.  Steps:
//   (1) Lie algebra of Aut(A) cap C(eta) over F1 (same linear system as cc_lie_tail.m);
//   (2) a generic element X (integer combination), its minimal polynomial over F1 and its factorisation;
//   (3) if every eta-block of X splits over F1: the eigenbasis P over F1, and the support of omega (built from the
//       generic point pt, mapped to F1) in that basis;
// so the maximal torus of the general member and the support used by cc_newbasis are defined over the function field.
Fspec := CoefficientRing(Ft);
nv := Rank(Ft);
S1 := Type(Fspec) eq FldFunRat;
K0 := S1 select BaseRing(Fspec) else Fspec;
P1 := PolynomialRing(K0, nv);
F1 := FieldOfFractions(P1);
function CoefTo(c, S1, K0)
    if S1 then return K0!(Evaluate(Numerator(c), [ K0!1 : k in [1..Rank(Parent(c))] ]) / Evaluate(Denominator(c), [ K0!1 : k in [1..Rank(Parent(c))] ])); end if;
    return K0!c;
end function;
function PolTo(f, P1, S1, K0)
    cs, ms := CoefficientsAndMonomials(f);
    return &+[ P1 | CoefTo(cs[i], S1, K0) * &*[ P1 | P1.j^Degree(ms[i], j) : j in [1..Rank(P1)] ] : i in [1..#cs] ];
end function;
function ToF1(x, Ft, F1, P1, S1, K0)
    x := Ft!x;
    return F1!(PolTo(Numerator(x), P1, S1, K0)) / F1!(PolTo(Denominator(x), P1, S1, K0));
end function;
tG := Realtime();
Es := Matrix(F1, NRel, D^2, [ ToF1(Eg[i,j], Ft, F1, P1, S1, K0) : j in [1..D^2], i in [1..NRel] ]);
printf "GEN_S1 %o s_set_to_1=%o rank=%o\n", label, S1, Rank(Es);
assert Rank(Es) eq NRel;
allowed := func< a, b | NU0[a] eq NU0[b] >;
I4 := IdentityMatrix(F1, D);
Q := KernelMatrix(Transpose(Es));
idx := [ <a, b> : a in [1..D], b in [1..D] | allowed(a, b) ];
rows := [];
for ab in idx do
    Dm := ZeroMatrix(F1, D, D); Dm[ab[1], ab[2]] := 1;
    Append(~rows, Eltseq(Q * (KroneckerProduct(Dm, I4) + KroneckerProduct(I4, Dm)) * Transpose(Es)));
end for;
Lie := KernelMatrix(Matrix(F1, #idx, #rows[1], &cat rows));
mats := [ &+[ Lie[k, i] * Matrix(F1, D, D, [ <idx[i][1], idx[i][2], 1> ]) : i in [1..#idx] ] : k in [1..Nrows(Lie)] ];
printf "GENLIE %o dim=%o (%.1os)\n", label, #mats, Realtime(tG);
for X in mats do printf "GENLIEBASIS %o %o\n", label, Eltseq(X); end for;
SetSeed(1);
X := &+[ Random([1..50]) * Xk : Xk in mats ];
// per eta-block: minimal polynomial, factorisation over F1, eigenvectors
P := ZeroMatrix(F1, D, D); col := 0; split := true;
for a in [1..D] do
    if exists{b : b in [1..a-1] | NU0[b] eq NU0[a]} then continue; end if;
    blk := [ b : b in [1..D] | NU0[b] eq NU0[a] ];
    Xb := Submatrix(X, blk, blk);
    mp := MinimalPolynomial(Xb);
    fac := Factorization(mp);
    printf "GENBLOCK %o block=%o minpoly_degree=%o factor_degrees=%o squarefree=%o\n", label, blk, Degree(mp),
        [ <Degree(f[1]), f[2]> : f in fac ], forall{f : f in fac | f[2] eq 1};
    if exists{f : f in fac | Degree(f[1]) gt 1} then split := false; continue; end if;
    for f in fac do
        r := -Coefficient(f[1], 0) / Coefficient(f[1], 1);
        Eb := Basis(Eigenspace(Transpose(Xb), r));
        for v in Eb do
            col +:= 1;
            for i in [1..#blk] do P[blk[i], col] := v[i]; end for;
        end for;
    end for;
end for;
okP := split and col eq D and Rank(P) eq D;
printf "GENEIGENBASIS %o split_over_F1=%o ok=%o P=%o\n", label, split, okP, Eltseq(P);
if okP then
    // omega of the generic point (orbit expansion as in stageC / cc_orbit_tail.m), mapped to F1
    omega := AssociativeArray();
    for k in [1..NC] do
        w := Words[k]; coef := F1!1;
        for step in [1..D] do
            if IsDefined(omega, w) then break; end if;
            omega[w] := ToF1(pt[k], Ft, F1, P1, S1, K0) * coef;
            coef *:= ToF1(etaF[w[D]], Ft, F1, P1, S1, K0);
            w := [w[D]] cat w[1..D-1];
        end for;
    end for;
    Pt := Transpose(P^-1);
    omy := AssociativeArray();
    for w in Keys(omega) do
        c := omega[w];
        if c eq 0 then continue; end if;
        lists := [ [ <j, Pt[w[k], j]> : j in [1..D] | Pt[w[k], j] ne 0 ] : k in [1..4] ];
        for t1 in lists[1], t2 in lists[2], t3 in lists[3], t4 in lists[4] do
            u := [ t1[1], t2[1], t3[1], t4[1] ];
            v := c * t1[2] * t2[2] * t3[2] * t4[2];
            omy[u] := (IsDefined(omy, u) select omy[u] else F1!0) + v;
        end for;
    end for;
    words := Sort([ &cat[ IntegerToString(d) : d in u ] : u in Keys(omy) | omy[u] ne 0 ]);
    printf "GENNEWSUPPORT %o %o\n", label, words;
end if;
printf "GENLIEDONE %o (%.1os)\n", label, Realtime(tG);
quit;
