// Twist a known algebra to semisimple Nakayama (canonical unipotent twist,
// notes/twisting_and_connectivity.tex, Thm 1.4) and rewrite it in a basis
// where the Nakayama automorphism is diagonal.
//   magma -b name:=AlgebraH [spec:=1] twist_diag.m
// spec:=1 -> specialise the parameters at a random rational point first
// (fallback when the exact splitting field is too slow).
// Writes out/<name>.m (self-contained: field tower, relations, eta) and prints
//   TW <name> ...   progress / verdict lines
SetColumns(0);
SetQuitOnError(true);
load "Algebras.m";
load "NakayamaQuiet.m";
load "alglist.m";
if not assigned spec then spec := "0"; end if;
Spec := spec eq "1";
pt := [];

alg := 0;
for pr in AllAlgs do if pr[1] eq name then alg := pr[2]; end if; end for;
error if Type(alg) eq RngIntElt, "unknown algebra " cat name;
K := CoefficientRing(alg[2]);          // repo tuples sometimes carry the wrong field in slot 1
Gens := alg[4];
t0 := Realtime();

// ---------------------------------------------------------------- helpers
IsBase := func< F | Type(F) in {FldRat, FldNum, FldCyc, FldQuad} >;
Mono := [ Gens[(k-1) div 4 + 1] * Gens[(k-1) mod 4 + 1] : k in [1..16] ];   // x_a x_b at (a-1)*4+b
CoefRows := func< rels, F | Matrix(F, #rels, 16, [ [ F!MonomialCoefficient(r, m) : m in Mono ] : r in rels ]) >;
function MakeAlg(F, Rm)
    FA<x1,x2,x3,x4> := FreeAlgebra(F, 4);
    xs := [x1,x2,x3,x4];
    rels := [ &+[ FA | Rm[i,k] * xs[(k-1) div 4 + 1] * xs[(k-1) mod 4 + 1] : k in [1..16] | Rm[i,k] ne 0 ] : i in [1..Nrows(Rm)] ];
    return <F, FA, rels, xs>;
end function;
IsSemisimple := func< M | Degree(mp) eq 1 or Discriminant(mp) ne 0 where mp is MinimalPolynomial(M) >;
PreservesR := func< Rm, g | Rank(VerticalJoin(Rm, Rm * TensorProduct(g, g))) eq Nrows(Rm) >;

// ---------------------------------------------------------------- 0. optional specialisation
function SpecB(f, pt)
    F := Parent(f);
    if IsBase(F) then return f; end if;
    num := Numerator(f); den := Denominator(f);
    if Type(Parent(num)) eq RngUPol then
        a := Evaluate(num, pt[1]); b := Evaluate(den, pt[1]);
    else
        a := Evaluate(num, pt[1..Rank(Parent(num))]); b := Evaluate(den, pt[1..Rank(Parent(num))]);
    end if;
    error if b eq 0, "zero denominator";
    return a/b;
end function;

Rm := CoefRows(alg[3], K);
if Spec and not IsBase(K) then
    ng := Rank(Parent(Numerator(K!1)));
    B := Parent(SpecB(K!1, [ 3/7 : i in [1..ng] ]));
    repeat
        pt := [ Random([-97..97]) / Random([2..53]) : i in [1..ng] ];
        ok := true;
        try Rs := Matrix(B, 6, 16, [ SpecB(x, pt) : x in Eltseq(Rm) ]); catch e ok := false; end try;
    until ok and Rank(Rs) eq 6;
    printf "TW %o SPEC point %o\n", name, pt;
    K := B; Rm := Rs;
end if;
A0 := MakeAlg(K, Rm);
Sq := func< X | MatrixAlgebra(BaseRing(X), 4)!Eltseq(X) >;       // square-matrix type
M := Sq(nakayamaAut(A0));
printf "TW %o field %o, nakayama computed (%.1os)\n", name, K, Realtime(t0);

// ---------------------------------------------------------------- 1. unipotent twist
twisted := false;
if not IsSemisimple(M) then
    cp := CharacteristicPolynomial(M);
    p := cp div Gcd(cp, Derivative(cp));                 // squarefree part
    Hor := func< f, X | &+[ c[i] * X^(i-1) : i in [1..#c] ] where c is Coefficients(f) >;
    s := M;
    for it in [1..10] do
        ps := Hor(p, s);
        if IsZero(ps) then break; end if;
        s := s - ps * Hor(Derivative(p), s)^-1;
    end for;
    error if not IsZero(Hor(p, s)), "Newton iteration for mu_s did not converge";
    Ms := s; U := Ms^-1 * M;
    Id := MatrixAlgebra(K, 4)!1;
    Nl := &+[ (-1)^(k+1) * (U - Id)^k / k : k in [1..3] ];
    Exp := func< X | &+[ X^k / Factorial(k) : k in [0..3] ] >;
    ok := false;
    for g in [Nl, Transpose(Nl)] do
        for sg in [-1, 1] do
            sig := Exp(sg * g / 4);
            if not PreservesR(Rm, sig) then continue; end if;
            Rt := Rm * TensorProduct(sig^-1, Id);
            At := MakeAlg(K, Rt);
            Mt := Sq(nakayamaAut(At));
            printf "TW %o try %o sign %o: sigma automorphism, twisted mu semisimple=%o, = mu_s: %o\n",
                name, g eq Nl select "N" else "N^T", sg, IsSemisimple(Mt), Mt eq Ms;
            if IsSemisimple(Mt) then ok := true; break g; end if;
        end for;
    end for;
    error if not ok, "no unipotent twist made the Nakayama semisimple";
    twisted := true; Sigma := sig; Rm := Rt; M := Mt;
    printf "TW %o TWISTED sigma=%o (%.1os)\n", name, Eltseq(Sigma), Realtime(t0);
end if;

// ---------------------------------------------------------------- 2. field tower, split the charpoly
// multivariate rational function field -> tower of univariate ones (Magma can only
// extend univariate ones); then adjoin roots of irreducible factors until split.
Base := K; nv := 0; vnames := [];
if not IsBase(K) then
    Base := BaseRing(K);
    nv := Rank(Parent(Numerator(K!1)));
    vnames := [ Sprint(K.i) : i in [1..nv] ];
end if;
Tw := Base; tg := [];
for i in [1..nv] do
    Tw := FunctionField(Tw); AssignNames(~Tw, [vnames[i]]);
    tg := [ Tw!x : x in tg ] cat [ Tw.1 ];
end for;
function ToTower(x)
    if IsBase(Parent(x)) then return Tw!x; end if;
    num := Numerator(x); den := Denominator(x);
    if Type(Parent(num)) eq RngUPol then
        return Evaluate(Parent(num)!num, tg[1]) / Evaluate(Parent(den)!den, tg[1]);
    end if;
    return Evaluate(num, tg) / Evaluate(den, tg);
end function;
T := Tw;
MT := Matrix(T, 4, 4, [ ToTower(x) : x in Eltseq(M) ]);
RT := Matrix(T, 6, 16, [ ToTower(x) : x in Eltseq(Rm) ]);
exts := [];              // polynomials adjoined, as strings in X over the previous field
function NonLinear(pol, F)
    return [ fa[1] : fa in Factorization(PolynomialRing(F)!pol) | Degree(fa[1]) gt 1 ];
end function;
cpT := CharacteristicPolynomial(MT);
nl := NonLinear(cpT, T);
while #nl gt 0 do
    q := nl[1];
    PX<X> := PolynomialRing(T);
    Append(~exts, Sprint(PX!q));
    T := ext< T | PX!q >;
    AssignNames(~T, [ "r" cat IntegerToString(#exts) ]);
    printf "TW %o adjoin root of %o (degree %o) (%.1os)\n", name, exts[#exts], Degree(q), Realtime(t0);
    MT := ChangeRing(MT, T); RT := ChangeRing(RT, T);
    nl := NonLinear(cpT, T);
end while;
ev := [ r[1] : r in Roots(PolynomialRing(T)!cpT) ];
printf "TW %o split: %o eigenvalue(s), %o extension(s) (%.1os)\n", name, #ev, #exts, Realtime(t0);

// ---------------------------------------------------------------- 3. eigenbasis, rewrite, verify
done := false;
for conv in ["row", "col"] do
    X := conv eq "row" select MT else Transpose(MT);
    rows := [];
    for l in ev do rows cat:= [ Eltseq(b) : b in Basis(Kernel(X - l)) ]; end for;
    if #rows ne 4 then continue; end if;
    P := Matrix(T, 4, 4, &cat rows);                      // y_k = sum_j P[k,j] x_j
    Pinv := P^-1;
    RD := EchelonForm(RT * TensorProduct(Pinv, Pinv));
    AD := MakeAlg(T, RD);
    MD := nakayamaAut(AD);
    if IsDiagonal(MD) then
        done := true;
        Eta := [ MD[i,i] : i in [1..4] ];
        printf "TW %o DIAGONAL (%o convention) eta=%o (%.1os)\n", name, conv, Eta, Realtime(t0);
        break;
    end if;
end for;
error if not done, "eigenbasis rewrite did not give a diagonal Nakayama";

// ---------------------------------------------------------------- 4. write out/<name>.m
function BaseString(B)
    if Type(B) eq FldRat then return "Rationals()"; end if;
    if Type(B) eq FldCyc then return Sprintf("CyclotomicField(%o)", CyclotomicOrder(B)); end if;
    return Sprintf("NumberField(%o)", Sprint(DefiningPolynomial(B), "Magma"));
end function;
out := Sprintf("// %o: %o, Nakayama diagonal%o\n", name,
    twisted select "canonical unipotent twist" else "not twisted", Spec select ", SPECIALISED at " cat Sprint(pt) else "");
bn := IsBase(Base) and Type(Base) ne FldRat select Sprint(Base.1) else "";
out cat:= Sprintf("B%o := %o;\nF0 := B;\n", bn ne "" select "<" cat bn cat ">" else "", BaseString(Base));
for i in [1..nv] do out cat:= Sprintf("F%o<%o> := FunctionField(F%o);\n", i, vnames[i], i-1); end for;
for j in [1..#exts] do
    out cat:= Sprintf("PX<X> := PolynomialRing(F%o);\nF%o<r%o> := ext< F%o | %o >;\n", nv+j-1, nv+j, j, nv+j-1, exts[j]);
end for;
out cat:= Sprintf("K := F%o;\nFA<x1,x2,x3,x4> := FreeAlgebra(K, 4);\n", nv + #exts);
out cat:= "Rels := [\n  " cat Join([ Sprint(r) : r in AD[3] ], ",\n  ") cat "\n];\n";
out cat:= "Eta := [ " cat Join([ Sprint(e) : e in Eta ], ", ") cat " ];\n";
out cat:= Sprintf("Twisted := %o;\n", twisted);
out cat:= Sprintf("Alg := <K, FA, Rels, [x1,x2,x3,x4]>;\n");
Write("out/" cat name cat ".m", out : Overwrite := true);
printf "TW %o DONE twisted=%o spec=%o exts=%o (%.1os)\n", name, twisted, Spec, #exts, Realtime(t0);
quit;
