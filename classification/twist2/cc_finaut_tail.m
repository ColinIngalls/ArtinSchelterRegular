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
P3<X3> := PolynomialRing(SF);
om0 := 0;
for ff in Factorization(X3^(MM div N) - SF!z) do
    if Degree(ff[1]) eq 1 then cand := -Coefficient(ff[1], 0); else L3 := ext< SF | ff[1] >; cand := L3.1; end if;
    if forall{p : p in PrimeDivisors(MM) | cand^(MM div p) ne 1} then om0 := cand; break; end if;
end for;
assert om0 ne 0 and Parent(om0) eq SF;
// ---- finite automorphism group (dim Aut = 1): enumerate Aut cap C(nu) with det = 1, twist 0
Ey := Esy; Qy := KernelMatrix(Transpose(Ey));
PR := PolynomialRing(SF, D^2);
allowed := func< a, b | nuE[a] eq nuE[b] >;
sig := Matrix(PR, D, D, [ allowed(a, b) select PR.((a-1)*D + b) else PR!0 : b in [1..D], a in [1..D] ]);
eqs := Eltseq(ChangeRing(Qy, PR) * KroneckerProduct(sig, sig) * Transpose(ChangeRing(Ey, PR)));
eqs cat:= [ Determinant(sig) - 1 ] cat [ PR.((a-1)*D + b) : a in [1..D], b in [1..D] | not allowed(a, b) ];
I0 := ideal< PR | eqs >;
printf "FINAUT %o dim=%o\n", label, Dimension(I0);
// points over a splitting field: triangular decomposition, then roots
pts := [];
L := SF;
for tries in [1..6] do
    V := Variety(I0, L);
    if #V eq QuotientDimension(I0) then break; end if;   // all points rational over L (I0 radical assumed; checked below)
    // enlarge L by a factor of a univariate eliminant that does not split
    grew := false;
    for k in [1..D^2] do
        f := UnivariatePolynomial(Basis(EliminationIdeal(I0, {PR.k}))[1]);
        for ff in Factorization(ChangeRing(f, L)) do
            if Degree(ff[1]) gt 1 then L := ext< L | ff[1] >; grew := true; break; end if;
        end for;
        if grew then break; end if;
    end for;
    if not grew then break; end if;
end for;
printf "FINAUT %o points=%o degree=%o radical=%o\n", label, #V, QuotientDimension(I0), IsRadical(I0);
omL := ChangeRing(omy, L);
IL := IdentityMatrix(L, D);
for pt in V do
    g := Matrix(L, D, D, [ pt[(a-1)*D + b] : b in [1..D], a in [1..D] ]);
    g4 := KroneckerProduct(KroneckerProduct(g, g), KroneckerProduct(g, g));
    img := omL * Transpose(g4);   // omega as row vector of coefficients; sigma^{(x)4} acts on coefficient columns
    k := [ i : i in [1..D^4] | omL[i] ne 0 ][1];
    hd := img[k] / omL[k];
    assert img eq hd * omL;
    nuM := DiagonalMatrix(L, [ (L!om0)^(nuE[i]) : i in [1..D] ]);
    nu2 := hd^-1 * g^4 * nuM;
    ordn := 0;
    for e in Divisors(4 * MM * 8) do if nu2^e eq IL then ordn := e; break; end if; end for;
    offd := exists{<a,b> : a in [1..D], b in [1..D] | a ne b and g[a,b] ne 0};
    printf "AUTELT %o nondiag=%o order(g mod scalars)=? hdet_ok nu''_order=%o eigen_of_nu''=%o\n", label, offd, ordn, Eigenvalues(nu2);
end for;

// ---- closure: G abelian? and Aut(A^g) = G for every g in G (sigma in Aut(A^g) iff sigma (x) g sigma g^-1 preserves R)
Gs := [ Matrix(L, D, D, [ pt[(a-1)*D + b] : b in [1..D], a in [1..D] ]) : pt in V ];
ab := forall{ <g, h> : g in Gs, h in Gs | g * h eq h * g };
printf "CLOSURE %o |G det1|=%o abelian=%o\n", label, #Gs, ab;
EyL := ChangeRing(Ey, L); QyL := KernelMatrix(Transpose(EyL));
PL := PolynomialRing(L, D^2);
sg := Matrix(PL, D, D, [ PL.((a-1)*D + b) : b in [1..D], a in [1..D] ]);
allsame := true;
for g in Gs do
    gP := ChangeRing(g, PL); giP := ChangeRing(g^-1, PL);
    eqg := Eltseq(ChangeRing(QyL, PL) * KroneckerProduct(sg, gP * sg * giP) * Transpose(ChangeRing(EyL, PL)));
    Ig := ideal< PL | eqg cat [ Determinant(sg) - 1 ] >;
    if Dimension(Ig) ne 0 then printf "CLOSURE %o twist by g: dim Aut > 1\n", label; allsame := false; continue; end if;
    Vg := Variety(Ig, L);
    same := QuotientDimension(Ig) eq #Gs and #Vg eq #Gs and
            forall{ q : q in Vg | Matrix(L, D, D, [ q[(a-1)*D + b] : b in [1..D], a in [1..D] ]) in Gs };
    if not same then allsame := false; printf "CLOSURE %o twist by g: Aut differs (points %o, qdim %o)\n", label, #Vg, QuotientDimension(Ig); end if;
end for;
printf "CLOSURE %o Aut(A^g)=G for all g: %o\n", label, allsame;
printf "FINDONE %o\n", label;
quit;
