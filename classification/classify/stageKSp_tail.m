// ---- Kodaira-Spencer test at a random specialisation (appended to the stage-C part of a stage-K job, i.e.
// everything before "// ---- stage K tail"; DoHilbert := false).  Same quantities as stageKS_tail.m, but the
// rows r_i and their derivatives (Ft variables and stratum parameters s_j) are computed over Ft and then
// specialised at random integers (every level of Ft = ...(K(s))(t) or K(s, t)), so all ranks are over a
// number field.  Ranks only drop under specialisation, dim Z only grows; hence
//   dim(B + KS) = dim Z at the point  =>  the point is a smooth point of X_3 = {dim A_3 = dim A_3(R)} and the
//   GL(V).family is dense near it: COMPONENT (a certificate, same conclusion as the generic test);
//   otherwise NOT_COMPONENT_AT_POINT (generic values agree for a random point with high probability;
//   rerun with another KSPSEED to corroborate).
if not assigned KSPSEED then KSPSEED := 1; end if;
if not assigned KSPRANGE then KSPRANGE := 50; end if;
tS := Realtime();
w2 := func< a, b | (a-1)*D + b >;
w3 := func< a, b, cc | ((a-1)*D + (b-1))*D + cc >;
SetSeed(KSPSEED);
// specialisation, level by level, down to a field that is not a rational function field
function SpecVals(L)
    vs := [* *];
    while Type(L) eq FldFunRat do
        Append(~vs, [ BaseRing(L)!Random([1..KSPRANGE]) : j in [1..Rank(L)] ]);
        L := BaseRing(L);
    end while;
    return vs, L;
end function;
vals, KK := SpecVals(Ft);
function Spec(x)
    lev := 1;
    while Type(Parent(x)) eq FldFunRat do
        d := Evaluate(Denominator(x), vals[lev]);
        error if d eq 0, "KSP: specialisation hits a denominator (change KSPSEED)";
        x := Evaluate(Numerator(x), vals[lev]) / d;
        lev +:= 1;
    end while;
    return KK!x;
end function;
// independent rows of Mg over Ft
sel := []; Msel := ZeroMatrix(Ft, 0, D^2);
for i in [1..NR] do
    M2 := VerticalJoin(Msel, Submatrix(Mg, i, 1, 1, D^2));
    if Rank(M2) gt #sel then Append(~sel, i); Msel := M2; end if;
    if #sel eq NRel then break; end if;
end for;
rrG := [ [ Msel[i, j] : j in [1..D^2] ] : i in [1..NRel] ];
// derivatives over Ft (as in stageKS_tail.m), then specialise
function DerivS(x, j)
    num := Numerator(x); den := Denominator(x);
    dp := function(f)
        cs := Coefficients(f); ms := Monomials(f);
        return &+[ Parent(f) | Derivative(cs[k], j) * ms[k] : k in [1..#cs] ];
    end function;
    return (Ft!dp(num) * Ft!den - Ft!num * Ft!dp(den)) / Ft!den^2;
end function;
derivs := [ func< x | Derivative(x, k) > : k in [1..Rank(Ft)] ];
if m gt 0 and not (Ft cmpeq F) and Type(BaseRing(Ft)) eq FldFunRat and BaseRing(Ft) cmpeq F then
    derivs cat:= [ func< x | DerivS(x, j) > : j in [1..m] ];
end if;
rr := [ [ Spec(x) : x in r ] : r in rrG ];
KSv := [ &cat[ [ Spec(dd(rrG[i][j])) : j in [1..D^2] ] : i in [1..NRel] ] : dd in derivs ];
assert Rank(Matrix(KK, rr)) eq NRel;
// the KS-tail computation over KK
S3 := ZeroMatrix(KK, 2*NRel*D, D^3);
row := 0; sidx := [];
for i in [1..NRel] do for cc in [1..D] do
    row +:= 1; Append(~sidx, <i, cc, true>);
    for a, b in [1..D] do S3[row, w3(a, b, cc)] +:= rr[i][w2(a, b)]; end for;
end for; end for;
for i in [1..NRel] do for a in [1..D] do
    row +:= 1; Append(~sidx, <i, a, false>);
    for b, cc in [1..D] do S3[row, w3(a, b, cc)] +:= rr[i][w2(b, cc)]; end for;
end for; end for;
L3 := KernelMatrix(Transpose(S3));
Syz := KernelMatrix(S3);
nU := NRel * D^2; nL := Nrows(L3);
Mcond := ZeroMatrix(KK, nU, Nrows(Syz) * nL);
for s in [1..Nrows(Syz)] do
    for rw in [1..#sidx] do
        sg := Syz[s, rw];
        if sg eq 0 then continue; end if;
        i, cc, right := Explode(sidx[rw]);
        for p, q in [1..D] do
            u := (i-1)*D^2 + w2(p, q);
            col := right select w3(p, q, cc) else w3(cc, p, q);
            for l in [1..nL] do
                if L3[l, col] ne 0 then Mcond[u, (s-1)*nL + l] +:= sg * L3[l, col]; end if;
            end for;
        end for;
    end for;
end for;
dimZt := nU - Rank(Mcond);
zero16 := [ KK!0 : j in [1..D^2] ];
HomRR := [ &cat[ k eq i select rr[j] else zero16 : k in [1..NRel] ] : i, j in [1..NRel] ];
Bv := [];
for p, q in [1..D] do
    phis := [];
    for i in [1..NRel] do
        ph := zero16;
        for a, b in [1..D] do
            cf := rr[i][w2(a, b)];
            if cf eq 0 then continue; end if;
            if a eq q then ph[w2(p, b)] +:= cf; end if;
            if b eq q then ph[w2(a, p)] +:= cf; end if;
        end for;
        Append(~phis, ph);
    end for;
    Append(~Bv, &cat phis);
end for;
rH := Rank(Matrix(KK, HomRR));
rB := Rank(Matrix(KK, HomRR cat Bv)) - rH;
rBK := #KSv eq 0 select rB else Rank(Matrix(KK, HomRR cat Bv cat KSv)) - rH;
dimZ := dimZt - rH;
ksv := rBK eq dimZ select "COMPONENT" else (rBK gt dimZ select "KS_ERROR" else "NOT_COMPONENT_AT_POINT");
printf "KSPVERDICT %o %o HH2=%o KSrank=%o params=%o dimZ=%o dimB=%o homRR=%o dimA3=%o seed=%o (%.1os)\n",
    label, ksv, dimZ - rB, rBK - rB, #KSv, dimZ, rB, rH, Nrows(L3), KSPSEED, Realtime(tS);
quit;
