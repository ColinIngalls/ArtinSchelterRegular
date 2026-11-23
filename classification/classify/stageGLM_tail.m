// ---- stage GLM: NON-regularity test via the bi-Galois algebra GL_m(e,f) of Huang-Nguyen-Vashaw-Veerapen-Wang
// (arXiv:2507.05612, relations (2.5), Thm 3.3.5).  Appended to the stage-C part of a stage-K job (make_stageGLM.sh).
// At a random point of the family (as stageKM_tail.m), reduce mod a prime GLP that splits K, W_4 = R V V cap V R V cap V V R
// (the superpotential w of A_pt, if A_pt is Koszul AS-regular then A_pt = A(w,2)), and GL_4(w, f_poly) as in
// fromClaude/glm/glm_test/glm.py (test superpotential first, as there).  1 in a Groebner basis => GL = 0 => A(w,2) is not
// Koszul AS-regular => A_pt is not (over GF(GLP), at that point).  A growing GB is no evidence of anything rigorous.
if not assigned GLSEED then GLSEED := 1; end if;
if not assigned GLMAXDEG then GLMAXDEG := 5; end if;
if not assigned HPRANGE then HPRANGE := 50; end if;
if not assigned GLPMIN then GLPMIN := 30000; end if;
tS := Realtime();
SetSeed(GLSEED);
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
        error if d eq 0, "GLM: specialisation hits a denominator (change GLSEED)";
        x := Evaluate(Numerator(x), vals[lev]) / d;
        lev +:= 1;
    end while;
    return KK!x;
end function;
EsK := [ [ Spec(Eg[i, j]) : j in [1..D^2] ] : i in [1..NRel] ];
// reduction KK -> GF(GLP)
if Type(KK) eq FldRat then
    KA := KK; GLP := NextPrime(GLPMIN);
    while exists{x : x in &cat EsK | Denominator(x) mod GLP eq 0} do GLP := NextPrime(GLP); end while;
    GK := GF(GLP);
    red := func< x | GK!Numerator(x) / GK!Denominator(x) >;
else
    KA := AbsoluteField(KK);
    fpol := DefiningPolynomial(KA);
    GLP := GLPMIN;
    repeat
        GLP := NextPrime(GLP);
        ok := forall{c : c in Coefficients(fpol) | Denominator(c) mod GLP ne 0} and Numerator(LeadingCoefficient(fpol)) mod GLP ne 0;
        if ok then
            rts := Roots(PolynomialRing(GF(GLP))!fpol);
            ok := #rts gt 0;
        end if;
    until ok;
    GK := GF(GLP); rt := rts[1][1];
    red := function(x)
        cs := Eltseq(KA!x);
        return &+[ GK!Numerator(cs[i]) / GK!Denominator(cs[i]) * rt^(i-1) : i in [1..#cs] ];
    end function;
end if;
Es := Matrix(GK, NRel, D^2, [ red(x) : x in &cat EsK ]);
if Rank(Es) lt NRel then printf "GLMVERDICT %o RANK_DROP seed=%o p=%o\n", label, GLSEED, GLP; quit; end if;
W := [* IdentityMatrix(GK, D), EchelonForm(Es) *];
for i in [3..D] do
    Wp := W[i-1];
    Append(~W, EchelonForm(BasisMatrix(RowSpace(KroneckerProduct(Wp, IdentityMatrix(GK, D))) meet
                                       RowSpace(KroneckerProduct(IdentityMatrix(GK, D), Wp)))));
end for;
printf "GLMDUAL %o %o seed=%o p=%o\n", label, [ Nrows(W[i]) : i in [1..D] ], GLSEED, GLP;
if Nrows(W[D]) ne 1 then printf "GLMVERDICT %o W4_DIM_%o seed=%o p=%o (not regular at this point if 0)\n", label, Nrows(W[D]), GLSEED, GLP; quit; end if;
wv := W[D][1];       // index (x1..x4) <-> 1 + sum (x_s - 1) D^(4-s): first letter most significant
widx := func< w | 1 + &+[ (w[s]-1)*D^(D-s) : s in [1..D] ] >;
Wd := [ [ w[1], w[2], w[3], w[4] ] : w in CartesianPower([1..D], D) ];
// nondegeneracy: V* -> V^(x)3 (contract the first letter) injective; and the D^2 x D^2 "relations" rank (= NRel expected)
Fl := Matrix(GK, D, D^(D-1), [ wv[widx([a, t[1], t[2], t[3]])] : t in CartesianPower([1..D], D-1), a in [1..D] ]);
Rw := Matrix(GK, D^2, D^2, [ wv[widx([a, b, c, d])] : d in [1..D], c in [1..D], b in [1..D], a in [1..D] ]);
printf "GLMW %o terms=%o flattening_rank=%o relation_rank=%o\n", label, #[ x : x in Eltseq(wv) | x ne 0 ], Rank(Fl), Rank(Rw);
if Rank(Fl) lt D then printf "GLMVERDICT %o DEGENERATE_W seed=%o p=%o\n", label, GLSEED, GLP; quit; end if;
// e = w (test), f = polynomial ring superpotential sum sgn(pi) x_pi
esp := [ <w, wv[widx(w)]> : w in Wd | wv[widx(w)] ne 0 ];
sgnp := func< w | (-1)^(#[ <s, t> : s, t in [1..D] | s lt t and w[s] gt w[t] ]) >;
fsp := [ <w, GK!sgnp(w)> : w in Wd | #Set(w) eq D ];
fval := AssociativeArray(); for t in fsp do fval[t[1]] := t[2]; end for;
GLA := FreeAlgebra(GK, 2*D*D + 2);
ga := func< j, i | GLA.(1 + (j-1)*D + (i-1)) >;              // a[j][i]
gb := func< i, j | GLA.(1 + D*D + (i-1)*D + (j-1)) >;        // b[i][j]
gD := GLA.(2*D*D + 1); gDi := GLA.(2*D*D + 2);
grels := [GLA|];
for j in Wd do                                                // (R1)
    r := &+[ t[2] * &*[ ga(j[s], t[1][s]) : s in [1..D] ] : t in fsp ] - wv[widx(j)] * gDi;
    if r ne 0 then Append(~grels, r); end if;
end for;
for j in Wd do                                                // (R2)
    r := &+[ t[2] * &*[ gb(j[s], t[1][s]) : s in [D..1 by -1] ] : t in esp ];
    if IsDefined(fval, j) then r -:= fval[j] * gD; end if;
    if r ne 0 then Append(~grels, r); end if;
end for;
grels cat:= [ gD*gDi - 1, gDi*gD - 1 ];                      // (R3)
for i, jj in [1..D] do                                        // (R4)
    Append(~grels, &+[ gb(i, k) * ga(k, jj) : k in [1..D] ] - (i eq jj select 1 else 0));
end for;
printf "GLMRELS %o %o relations\n", label, #grels;
verdict := "NO_ONE_UP_TO_DEG_" cat IntegerToString(GLMAXDEG);
for d in [D..GLMAXDEG] do
    t := Cputime();
    G := GroebnerBasis(grels, d);
    printf "GLMDEG %o degree %o #G %o time %o s\n", label, d, #G, Cputime(t);
    if exists{g : g in G | g eq GLA!1} then verdict := "GL_ZERO_NOT_REGULAR_AT_DEG_" cat IntegerToString(d); break; end if;
end for;
printf "GLMVERDICT %o %o seed=%o p=%o (%.1os)\n", label, verdict, GLSEED, GLP, Realtime(tS);
quit;
