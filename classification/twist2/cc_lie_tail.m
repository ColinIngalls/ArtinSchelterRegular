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
P := ZeroMatrix(SF, D, D); col := 0; okP := true;
for a in [1..D] do  // blocks: process each nu-eigenspace
    if exists{b : b in [1..a-1] | NU0[b] eq NU0[a]} then continue; end if;
    blk := [ b : b in [1..D] | NU0[b] eq NU0[a] ];
    Xb := Submatrix(XS, blk, blk);
    for r in Roots(MinimalPolynomial(Xb)) do
        Eb := Basis(Eigenspace(Transpose(Xb), r[1]));
        for v in Eb do
            col +:= 1;
            for i in [1..#blk] do P[blk[i], col] := v[i]; end for;
        end for;
    end for;
end for;
okP := col eq D and Rank(P) eq D;
printf "EIGENBASIS %o ok=%o P=%o\n", label, okP, Eltseq(P);
if okP then
    EsS := ChangeRing(Es, SF);
    // omega: (R V V) meet (V R V) meet (V V R)
    I4s := IdentityMatrix(SF, D); I16 := IdentityMatrix(SF, D^2);
    W1 := RowSpace(KroneckerProduct(EsS, I16)); W2 := RowSpace(KroneckerProduct(KroneckerProduct(I4s, EsS), I4s));
    W3 := RowSpace(KroneckerProduct(I16, EsS));
    Om := W1 meet W2 meet W3;
    printf "OMEGA %o dim=%o\n", label, Dimension(Om);
    om := Basis(Om)[1];
    Pt := Transpose(P^-1); P4 := KroneckerProduct(KroneckerProduct(Pt, Pt), KroneckerProduct(Pt, Pt));
    omy := om * P4;
    words := [ i : i in [1..D^4] | omy[i] ne 0 ];
    wstr := [ &cat[ IntegerToString(d + 1) : d in Reverse(Intseq(i - 1, D, 4)) ] : i in words ];
    printf "NEWSUPPORT %o %o\n", label, wstr;
    // also the pipeline-basis support, as a sanity check
    words0 := [ &cat[ IntegerToString(d + 1) : d in Reverse(Intseq(i - 1, D, 4)) ] : i in [1..D^4] | om[i] ne 0 ];
    printf "OLDSUPPORT %o %o\n", label, words0;
end if;
printf "LIEDONE %o\n", label;
quit;
