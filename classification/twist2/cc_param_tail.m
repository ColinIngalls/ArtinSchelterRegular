// appended after the REL lines of a stage-C script (header gives MM, NU0 = nu exponents * MM in the pipeline basis)
SetSeed(1);
Fspec := CoefficientRing(Ft);
nv := Rank(Ft);
ok := false; tries := 0;
while not ok and tries lt 20 do
    tries +:= 1;
    vals := [ Fspec!Random([2..60]) : i in [1..nv] ];
    try
        Es := Matrix(Fspec, NRel, D^2, [ Evaluate(Eg[i,j], vals) : j in [1..D^2], i in [1..NRel] ]);
        ok := Rank(Es) eq NRel;
    catch e
        ok := false;
    end try;
end while;
if Type(Fspec) eq FldFunRat then   // rank < 4 stratum: set s = 1 (torsion point eta0 = z^e, a twist of the generic member)
    K0 := BaseRing(Fspec);
    Es := Matrix(K0, NRel, D^2, [ Evaluate(Es[i,j], [ K0!1 : k in [1..Rank(Fspec)] ]) : j in [1..D^2], i in [1..NRel] ]);
    assert Rank(Es) eq NRel;
    Fspec := K0;
    printf "SPEC_S1 %o stratum parameters set to 1\n", label;
end if;
allowed := func< a, b | NU0[a] eq NU0[b] >;
I4 := IdentityMatrix(Fspec, D);
Q := KernelMatrix(Transpose(Es));
idx := [ <a, b> : a in [1..D], b in [1..D] | allowed(a, b) ];
rows := [];
for ab in idx do
    Dm := ZeroMatrix(Fspec, D, D); Dm[ab[1], ab[2]] := 1;
    Append(~rows, Eltseq(Q * (KroneckerProduct(Dm, I4) + KroneckerProduct(I4, Dm)) * Transpose(Es)));
end for;
Lie := KernelMatrix(Matrix(Fspec, #idx, #rows[1], &cat rows));
mats := [ &+[ Lie[k, i] * Matrix(Fspec, D, D, [ <idx[i][1], idx[i][2], 1> ]) : i in [1..#idx] ] : k in [1..Nrows(Lie)] ];
printf "LIE %o dim=%o\n", label, #mats;
for X in mats do printf "LIEBASIS %o %o\n", label, Eltseq(X); end for;
// generic element, its semisimplicity and eigenbasis
X := &+[ Random([1..50]) * Xk : Xk in mats ];
mp := MinimalPolynomial(X);
printf "MINPOLY %o %o squarefree=%o\n", label, mp, #[f : f in Factorization(mp) | f[2] gt 1] eq 0;
SF := SplittingField(mp);
XS := ChangeRing(X, SF);
P := ZeroMatrix(SF, D, D); col := 0; okP := true; perm := [];
for a in [1..D] do  // blocks: process each nu-eigenspace
    if exists{b : b in [1..a-1] | NU0[b] eq NU0[a]} then continue; end if;
    blk := [ b : b in [1..D] | NU0[b] eq NU0[a] ];
    Xb := Submatrix(XS, blk, blk);
    for r in Roots(MinimalPolynomial(Xb)) do
        Eb := Basis(Eigenspace(Transpose(Xb), r[1]));
        for v in Eb do
            col +:= 1; Append(~perm, blk[1]);
            for i in [1..#blk] do P[blk[i], col] := v[i]; end for;
        end for;
    end for;
end for;
okP := col eq D and Rank(P) eq D;
assert okP;
Pt := Transpose(P^-1);
EsS := ChangeRing(Es, SF);
Esy := EsS * KroneckerProduct(Pt, Pt);
nuE := [ NU0[perm[i]] : i in [1..D] ];
I4s := IdentityMatrix(SF, D); I16 := IdentityMatrix(SF, D^2);
Om := RowSpace(KroneckerProduct(Esy, I16)) meet RowSpace(KroneckerProduct(KroneckerProduct(I4s, Esy), I4s)) meet RowSpace(KroneckerProduct(I16, Esy));
assert Dimension(Om) eq 1;
omy := Basis(Om)[1];
wl := [ Reverse([ d + 1 : d in Intseq(i - 1, D, 4) ]) : i in [1..D^4] | omy[i] ne 0 ];
cont := [ [ #[k : k in w | k eq i] : i in [1..D] ] : w in wl ];
c0 := cont[1];
Mx := Matrix(Integers(), #cont - 1, D, &cat[ [ c[i] - c0[i] : i in [1..D] ] : c in cont[2..#cont] ]);
Sm, Um, Vm := SmithForm(Mx);
rr := Rank(Sm);
ds := [ Integers()!Sm[i,i] : i in [1..rr] ];
fin := [ [ Vm[j,i] / ds[i] : j in [1..D] ] : i in [1..rr] | ds[i] gt 1 ];
free := [ [ Integers()!Vm[j,i] : j in [1..D] ] : i in [rr+1..D] ];
// finite part of G_diag mod Z^4
grp := { [ Rationals()!0 : j in [1..D] ] };
repeat
    old := #grp;
    grp := grp join { [ (g[j] + f[j]) - Floor(g[j] + f[j]) : j in [1..D] ] : g in grp, f in fin };
until #grp eq old;
grp := Sort(SetToSequence(grp));
MM2 := Lcm([MM] cat [ Denominator(x) : x in g, g in grp ]);
P2<X2> := PolynomialRing(SF);
om := 0;
for ff in Factorization(X2^(MM2 div N) - SF!z) do
    if Degree(ff[1]) eq 1 then cand := -Coefficient(ff[1], 0); else L2 := ext< SF | ff[1] >; cand := L2.1; end if;
    if forall{p : p in PrimeDivisors(MM2) | cand^(MM2 div p) ne 1} then om := cand; break; end if;
end for;
assert om ne 0;
K2 := Parent(om);
nf := #free;
printf "PARAM %o support_words=%o rank=%o finite_twists=%o free=%o MM2=%o nu=%o/%o\n", label, #wl, rr + 1, #grp, free, MM2, nuE, MM;
Ey := ChangeRing(Esy, K2);
Qy := KernelMatrix(Transpose(Ey));
nvar := D^2 + 2 + 2 * nf;
PR := PolynomialRing(K2, nvar);
sv := [ PR.(D^2 + 2 + k) : k in [1..nf] ]; si := [ PR.(D^2 + 2 + nf + k) : k in [1..nf] ];
mono := func< e | &*[ PR | e[k] ge 0 select sv[k]^e[k] else si[k]^(-e[k]) : k in [1..nf] ] >;
for g in grp do
    // t_j = om^(g_j MM2) * mono(free_j);  nu'_i = nu_i t_i^4 / prod_j t_j^c0_j
    tc := [ om^(Integers()!(g[j] * MM2)) : j in [1..D] ];
    te := [ [ free[k][j] : k in [1..nf] ] : j in [1..D] ];
    hc := &*[ tc[j]^c0[j] : j in [1..D] ]; he := [ &+[ c0[j] * te[j][k] : j in [1..D] ] : k in [1..nf] ];
    nc := [ om^(nuE[i] * (MM2 div MM)) * tc[i]^4 / hc : i in [1..D] ];
    nE := [ [ 4 * te[i][k] - he[k] : k in [1..nf] ] : i in [1..D] ];
    sig := Matrix(PR, D, D, [ PR.((a-1)*D + b) : b in [1..D], a in [1..D] ]);
    tsig := Matrix(PR, D, D, [ (tc[a] / tc[b]) * mono([ te[a][k] - te[b][k] : k in [1..nf] ]) * PR.((a-1)*D + b) : b in [1..D], a in [1..D] ]);
    eqs := Eltseq(ChangeRing(Qy, PR) * KroneckerProduct(sig, tsig) * Transpose(ChangeRing(Ey, PR)));
    eqs cat:= [ Determinant(sig) * PR.(D^2 + 1) - 1 ] cat [ sv[k] * si[k] - 1 : k in [1..nf] ];
    offd := [];
    for a in [1..D], b in [1..D] do
        if a eq b then continue; end if;
        if nE[a] eq nE[b] then
            if nc[a] ne nc[b] then Append(~eqs, PR.((a-1)*D + b)); else Append(~offd, <a, b>); end if;
        else
            Append(~eqs, (nc[a] * mono(nE[a]) - nc[b] * mono(nE[b])) * PR.((a-1)*D + b)); Append(~offd, <a, b>);
        end if;
    end for;
    I := ideal< PR | eqs >;
    badl := [];
    for ab in offd do
        J := I + ideal< PR | PR.((ab[1]-1)*D + ab[2]) * PR.(D^2 + 2) - 1 >;
        if PR!1 in J then continue; end if;
        El := EliminationIdeal(J, D^2 + 2);
        Append(~badl, <ab, Basis(El)>);
    end for;
    nuord := Min([ k : k in Divisors(2 * MM2) | forall{x : x in nc | x^k eq 1} ] cat [10^6]);
    printf "PFAM %o twist=%o nu'_const_order=%o nu'_s_exps=%o nondiag_pairs=%o\n", label, g, nuord, nE, #badl;
    for b in badl do printf "  BAD %o pair=%o locus=%o\n", label, b[1], b[2]; end for;
end for;
printf "PARAMDONE %o\n", label;
quit;
