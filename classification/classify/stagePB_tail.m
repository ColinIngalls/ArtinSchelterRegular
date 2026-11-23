// ---- stage PB: Koszul certificate at a random point after a change of basis (appended like stageHp_tail.m;
// make_stagePB.sh J SEED).  For NOT_PBW candidates with H_{A^!} = (1+t)^D and A^! Frobenius at the generic point.
// Lemma (as Test D of stageR_tail.m): the family {g.R_t : g in GL_D, t} is irreducible and contains the generic
// relation space; if a point q of its closure (a specialisation R_p, a base change g.R_p, or a torus limit
// in_lam(g.R_p)) has H_{A_q^!} = (1+t)^D and A_q is Koszul (here: A_q^! has a quadratic GB), then the generic A is
// Koszul (semicontinuity), hence AS-regular (Smith: Koszul + A^! Frobenius).  So a certificate found here is exact
// for the generic point, although the point p is random.
// Base changes tried: elementary x_i = y_i + a y_j, (i, j) in PBPAIRS, a in PBA, plus the ratios of coefficients
// that make a relation factor (see below).
if not assigned PBSEED then PBSEED := 1; end if;
if not assigned HPRANGE then HPRANGE := 50; end if;
if not assigned LamMax then LamMax := 2; end if;
if not assigned PBA then PBA := [-3..3]; end if;
tS := Realtime();
SetSeed(PBSEED);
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
        error if d eq 0, "PB: specialisation hits a denominator (change PBSEED)";
        x := Evaluate(Numerator(x), vals[lev]) / d;
        lev +:= 1;
    end while;
    return KK!x;
end function;
Es := Matrix(KK, [ [ Spec(Eg[i, j]) : j in [1..D^2] ] : i in [1..NRel] ]);
if Rank(Es) lt NRel then printf "PBVERDICT %o RANK_DROP seed=%o\n", label, PBSEED; quit; end if;

function StdW(LMs, n, d)
    res := [];
    for w in CartesianPower([1..n], d) do
        ws := [w[i] : i in [1..d]]; std := true;
        for lm in LMs do
            l := #lm; if l gt d then continue; end if;
            for st in [1..(d-l+1)] do if ws[st..st+l-1] eq lm then std := false; break; end if; end for;
            if not std then break; end if;
        end for;
        if std then Append(~res, ws); end if;
    end for;
    return res;
end function;
function DualRelsR(FAd, Kmat, n, pm, op)
    ys := [ FAd.i : i in [1..n] ];
    return [ &+[ FAd | Kmat[r, j] * (op select ys[pm[(j-1) mod n + 1]] * ys[pm[(j-1) div n + 1]]
                                     else ys[pm[(j-1) div n + 1]] * ys[pm[(j-1) mod n + 1]])
                 : j in [1..n^2] | Kmat[r, j] ne 0 ] : r in [1..Nrows(Kmat)] ];
end function;
function DualH(Rm, n)
    Kmat := KernelMatrix(Transpose(Rm));
    FAd := FreeAlgebra(BaseRing(Rm), n);
    GB := GroebnerBasis(DualRelsR(FAd, Kmat, n, [1..n], false), n+1);
    LM := [ ElementToSequence(LeadingMonomial(g)) : g in GB ];
    return [ #StdW(LM, n, d) : d in [0..n+1] ];
end function;
function PBWSearch(Rm, n)
    Kmat := KernelMatrix(Transpose(Rm));
    FAd := FreeAlgebra(BaseRing(Rm), n);
    for op in [false, true] do
        for pi in Sym(n) do
            pm := [ i^pi : i in [1..n] ];
            GB := GroebnerBasis(DualRelsR(FAd, Kmat, n, pm, op), 3);
            if forall{g : g in GB | Degree(g) eq 2} then
                LM := [ ElementToSequence(LeadingMonomial(g)) : g in GB ];
                return true, Sprintf("order=%o op=%o", pm, op), [ #StdW(LM, n, d) : d in [0..n+1] ];
            end if;
        end for;
    end for;
    return false, "", [];
end function;
function InitialSpace(Rm, n, lam)
    wt := [ lam[(j-1) div n + 1] + lam[(j-1) mod n + 1] : j in [1..n^2] ];
    perm := [1..n^2];
    Sort(~perm, func< x, y | wt[x] ne wt[y] select wt[x] - wt[y] else x - y >);
    E := EchelonForm(Matrix(BaseRing(Rm), Nrows(Rm), n^2, [ [ Rm[r, perm[j]] : j in [1..n^2] ] : r in [1..Nrows(Rm)] ]));
    rows := [];
    for r in [1..Nrows(E)] do
        pv := [ j : j in [1..n^2] | E[r, j] ne 0 ];
        if #pv eq 0 then continue; end if;
        w0 := wt[perm[pv[1]]];
        row := [ BaseRing(Rm)!0 : j in [1..n^2] ];
        for j in pv do if wt[perm[j]] eq w0 then row[perm[j]] := E[r, j]; end if; end for;
        Append(~rows, row);
    end for;
    return EchelonForm(Matrix(BaseRing(Rm), #rows, n^2, rows));
end function;
expH := [ Binomial(D, i) : i in [0..D] ] cat [0];
// one point q: PBW directly, else a torus limit (lam in [-L..L]^(D-1) x {0})
function TryPoint(Rm, n, L)
    ok, why, H := PBWSearch(Rm, n);
    if ok and H eq expH then return true, "direct " cat why; end if;
    seen := [ EchelonForm(Rm) ];
    for v in CartesianPower([-L..L], n-1) do
        lam := [ v[i] : i in [1..n-1] ] cat [0];
        In := InitialSpace(Rm, n, lam);
        if exists{S : S in seen | S eq In} then continue; end if;
        Append(~seen, In);
        ok, why, H := PBWSearch(In, n);
        if ok and H eq expH then return true, Sprintf("lam=%o %o", lam, why); end if;
    end for;
    return false, Sprintf("initial_spaces=%o", #seen - 1);
end function;

Hp := DualH(Es, D);
printf "PBPOINT %o dual_hilbert %o seed=%o (%.1os)\n", label, Hp, PBSEED, Realtime(tS);
if Hp ne expH then printf "PBVERDICT %o DUAL_HILBERT_WRONG_AT_POINT seed=%o\n", label, PBSEED; quit; end if;
// PBPAIRS: the pairs (i, j) for y_i := x_i + a x_j (default all; pass the eta-eigenspace pairs to keep the
// eta-grading, e.g. [<3,4>, <4,3>] for st120 e=(5,1,3,3)).
if not assigned PBPAIRS then
    PBPAIRS := [ <i, j> : i, j in [1..D] | i ne j ];
end if;
mats := [* <"id", IdentityMatrix(KK, D)> *];
for pr in PBPAIRS do
    i := pr[1]; j := pr[2];
    for a in PBA do
        if a eq 0 then continue; end if;
        M := IdentityMatrix(KK, D); M[i, j] := KK!a;           // x_i = y_i + a y_j
        Append(~mats, <Sprintf("x%o=y%o+(%o)y%o", i, i, a, j), M>);
    end for;
end for;
// coefficients that make a relation x_k (x_i + c x_j) + ... factor: the ratio of the x_k x_j and x_k x_i
// coefficients in each relation (and of x_j x_k / x_i x_k), as a = -c... both signs tried
for pr in PBPAIRS do
    i := pr[1]; j := pr[2];
    cs := {};
    for r in [1..NRel] do for k in [1..D] do
        for t in [ <(k-1)*D+i, (k-1)*D+j>, <(i-1)*D+k, (j-1)*D+k> ] do
            if Es[r, t[1]] ne 0 and Es[r, t[2]] ne 0 then Include(~cs, Es[r, t[2]] / Es[r, t[1]]); end if;
        end for;
    end for; end for;
    for c in cs do for a in [c, -c, 1/c, -1/c] do
        M := IdentityMatrix(KK, D); M[i, j] := a;
        Append(~mats, <Sprintf("x%o=y%o+(%o)y%o", i, i, a, j), M>);
    end for; end for;
end for;
printf "PBINFO %o %o base changes, LamMax %o (%.1os)\n", label, #mats, LamMax, Realtime(tS);
found := false;
for mm in mats do
    Rm := Es * KroneckerProduct(mm[2], mm[2]);
    ok, why := TryPoint(Rm, D, LamMax);
    if ok then
        printf "PBVERDICT %o CERTIFIED_KOSZUL basis %o %o seed=%o (%.1os)\n", label, mm[1], why, PBSEED, Realtime(tS);
        found := true; break;
    end if;
end for;
if not found then printf "PBVERDICT %o FAIL %o base changes seed=%o (%.1os)\n", label, #mats, PBSEED, Realtime(tS); end if;
quit;
