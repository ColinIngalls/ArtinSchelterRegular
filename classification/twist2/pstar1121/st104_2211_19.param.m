load "SolvePipeline.m";
DoHilbert := false;
D := 4; NR := 16; NRel := 6;
StratumId := 104; Combo := "2211"; CompId := 19;
N := 16; E := [9, 13, 13, 1]; P := []; NC := 16;
Words := [[3, 4, 4, 4],[2, 4, 4, 4],[1, 3, 3, 3],[1, 2, 3, 3],[1, 3, 2, 3],[1, 3, 3, 2],[1, 2, 2, 3],[1, 2, 3, 2],[1, 3, 2, 2],[1, 2, 2, 2],[1, 1, 3, 4],[1, 1, 4, 3],[1, 3, 1, 4],[1, 1, 2, 4],[1, 1, 4, 2],[1, 2, 1, 4]];
Entries := [<12,16,1,[0, 0, 0, 0]>,<16,12,1,[0, 0, 0, 1]>,<16,15,1,[0, 0, 0, 2]>,<15,16,1,[0, 0, 0, 3]>,<8,16,2,[0, 0, 0, 0]>,<16,8,2,[0, 0, 0, 1]>,<16,14,2,[0, 0, 0, 2]>,<14,16,2,[0, 0, 0, 3]>,<3,11,3,[0, 0, 0, 0]>,<11,3,3,[0, 0, 1, 0]>,<11,9,3,[0, 0, 2, 0]>,<9,11,3,[0, 0, 3, 0]>,<3,7,4,[0, 0, 0, 0]>,<11,2,4,[0, 0, 1, 0]>,<10,9,4,[0, 0, 2, 0]>,<5,11,4,[0, 1, 2, 0]>,<3,10,5,[0, 0, 0, 0]>,<10,3,5,[0, 0, 1, 0]>,<7,9,5,[0, 1, 1, 0]>,<9,7,5,[0, 1, 2, 0]>,<2,11,6,[0, 0, 0, 0]>,<7,3,6,[0, 1, 0, 0]>,<11,5,6,[0, 1, 1, 0]>,<9,10,6,[0, 1, 2, 0]>,<3,6,7,[0, 0, 0, 0]>,<10,2,7,[0, 0, 1, 0]>,<6,9,7,[0, 1, 1, 0]>,<5,7,7,[0, 2, 1, 0]>,<2,7,8,[0, 0, 0, 0]>,<7,2,8,[0, 1, 0, 0]>,<10,5,8,[0, 1, 1, 0]>,<5,10,8,[0, 2, 1, 0]>,<2,10,9,[0, 0, 0, 0]>,<6,3,9,[0, 1, 0, 0]>,<7,5,9,[0, 2, 0, 0]>,<9,6,9,[0, 2, 1, 0]>,<2,6,10,[0, 0, 0, 0]>,<6,2,10,[0, 1, 0, 0]>,<6,5,10,[0, 2, 0, 0]>,<5,6,10,[0, 3, 0, 0]>,<4,3,11,[0, 0, 0, 0]>,<15,1,11,[0, 0, 0, 1]>,<9,13,11,[0, 0, 1, 1]>,<1,12,11,[1, 0, 1, 1]>,<3,4,12,[0, 0, 0, 0]>,<12,1,12,[0, 0, 1, 0]>,<13,9,12,[0, 0, 1, 1]>,<1,15,12,[1, 0, 1, 1]>,<4,9,13,[0, 0, 0, 0]>,<13,3,13,[0, 0, 0, 1]>,<3,13,13,[1, 0, 0, 1]>,<9,4,13,[1, 0, 1, 1]>,<4,2,14,[0, 0, 0, 0]>,<14,1,14,[0, 0, 0, 1]>,<5,13,14,[0, 1, 0, 1]>,<1,8,14,[1, 1, 0, 1]>,<2,4,15,[0, 0, 0, 0]>,<8,1,15,[0, 1, 0, 0]>,<13,5,15,[0, 1, 0, 1]>,<1,14,15,[1, 1, 0, 1]>,<4,5,16,[0, 0, 0, 0]>,<13,2,16,[0, 0, 0, 1]>,<2,13,16,[1, 0, 0, 1]>,<5,4,16,[1, 1, 0, 1]>];
// rings for stage C (same names as stage B so the printed generators parse)
SetColumns(0);
K<z> := CyclotomicField(N);
m := #P;
if m gt 0 then
    F := RationalFunctionField(K, m);
    AssignNames(~F, [ Sprintf("s%o", j) : j in [1..m] ]);
else
    F := K;
end if;
s1 := m ge 1 select F.1 else F!1; s2 := m ge 2 select F.2 else F!1; s3 := m ge 3 select F.3 else F!1;
R<[c]> := PolynomialRing(F, NC);
Gens := [ R | c[15]+z^2*c[16], c[14]+z*c[16], c[12]+z^2*c[13], c[11]+z*c[13], c[7]+(-z^5-1)*c[8]+z^5*c[9], c[4]+(z^3-1)*c[5]-z^3*c[6], c[10]*c[13]+(-z^7-z^6+z^4+z^3-z^2-z-1)*c[8]*c[16]+(z^7+z^6-z^4-z^3+z^2+z)*c[9]*c[16], c[8]*c[13]-z^5*c[9]*c[13]+z^5*c[5]*c[16]-c[6]*c[16], c[5]*c[13]+(-z^7+z^6-z^4+z^3+z^2-z)*c[6]*c[13]+(z^7-z^6+z^4-z^3-z^2+z-1)*c[3]*c[16], c[2]*c[13]-c[1]*c[16], c[8]*c[9]-z^5*c[9]^2-c[5]*c[10]+z^5*c[6]*c[10], c[8]^2+z^2*c[9]^2+(-z^5+z^3)*c[5]*c[10]+(z^5-z^3-z^2-1)*c[6]*c[10], c[6]*c[8]-c[5]*c[9]+(z^7-z^6-z^5+z^4-z^3-z^2+z)*c[6]*c[9]+(-z^7+z^6+z^5-z^4+z^3+z^2-z)*c[3]*c[10], c[5]*c[8]+(-z^5+z^3)*c[5]*c[9]+(-z^7+z^6+z^5-z^4+z^2-z)*c[6]*c[9]+(z^7-z^6+z^4-z^3-z^2+z-1)*c[3]*c[10], c[2]*c[8]+(z^7-z^6-z^5+z^4-z^2+z)*c[2]*c[9]+(-z^7+z^6+z^5-z^4+z^2-z-1)*c[1]*c[10], c[5]*c[6]+z^3*c[6]^2-c[3]*c[8]-z^3*c[3]*c[9], c[5]^2-z^6*c[6]^2+(-z^5+z^3)*c[3]*c[8]+(z^6+z^5-z^3-1)*c[3]*c[9], c[2]*c[5]+z^3*c[2]*c[6]-z^3*c[1]*c[8]-c[1]*c[9], c[2]*c[3]+(z^7+z^6-z^5-z^4+z^2+z-1)*c[1]*c[5]+(-z^7-z^6+z^5+z^4-z^2-z)*c[1]*c[6], c[6]^2*c[13]+(z^7+z^6-z^2-z-2)*c[3]*c[9]*c[13]+(z^2+z+1)*c[3]*c[5]*c[16]+(-z^7-z^6)*c[3]*c[6]*c[16], c[5]*c[9]^2+(-z^7+z^6-z^4+z^3+z^2-z)*c[6]*c[9]^2+(z^5+z^3)*c[6]^2*c[10]-c[3]*c[8]*c[10]+(z^7-z^6-z^5+z^4-2*z^3-z^2+z)*c[3]*c[9]*c[10], c[2]*c[9]^2+(z^7+z^6-z^2-z-2)*c[2]*c[6]*c[10]+(-z^7-z^6+1)*c[1]*c[8]*c[10]+(z^2+z)*c[1]*c[9]*c[10], c[6]^2*c[9]^2+(z^7+z^6-z^2-z-2)*c[3]*c[9]^3+(z^7+z^6-z^2-z-2)*c[6]^3*c[10]+(-3*z^7-3*z^6+3*z^2+3*z+4)*c[3]*c[6]*c[9]*c[10]+(z^7+z^6-z^2-z-1)*c[3]^2*c[10]^2 ];
// Stage C: one fibre component.  Header defines D, NR, NRel (see stage B),
// StratumId, Combo, CompId, N, E,
// P, NC, Words (orbit representatives, as sequences), Entries, and after the
// rings below are built, Gens (generators of the prime Q, in c[k], s1.., z).
// Steps:
//  1. generic point of Q over a field Ft (three methods, first that works):
//       a) rational coordinate projection: Q has degree 1 over F(U);
//       b) pure binomial prime: Smith form of the exponent lattice, adjoining
//          roots (s_j = u_j^L for the stratum parameters);
//       c) toric solve + linear elimination (SolvePipeline.m).
//       d) birational elimination in the c-coordinates, completing squares and
//          adjoining square roots when needed (param_elim.m).
//     CERTIFICATE: all generators vanish at the point and the Jacobian with
//     respect to the point's free parameters has the right rank.
//  2. exact rank of the relation matrix (must be NRel);
//  3. Hilbert series of the generic algebra, degree 3..8 (stop at first mismatch),
//     expected dim A_d = Binomial(d+D-1, D-1);
//  4. for survivors: relations, and moduli = dim of the component (projective)
//     minus dim of the orbit of the centraliser of eta (Lie algebra action).
function GPD(LMs, n)
    count := 0;
    for w in CartesianPower([1..D], n) do
        ws := [w[i] : i in [1..n]]; std := true;
        for lm in LMs do
            l := #lm; if l gt n then continue; end if;
            for st in [1..(n-l+1)] do if ws[st..st+l-1] eq lm then std := false; break; end if; end for;
            if not std then break; end if;
        end for;
        if std then count +:= 1; end if;
    end for;
    return count;
end function;

load "param_elim.m";
t0 := Realtime();
Q := ideal< R | Gens >;
dimQ := Dimension(Q);                     // affine dimension over F
label := Sprintf("%o %o %o", StratumId, Combo, CompId);
method := "NONE"; cert := false;

// ---------- a) rational coordinate projection
U := [];
for k in [1..NC] do
    if IsZero(EliminationIdeal(Q, {c[j] : j in U cat [k]})) then Append(~U, k); end if;
end for;
rest := [ k : k in [1..NC] | k notin U ];
FU := RationalFunctionField(F, #U);
R2 := PolynomialRing(FU, #rest);
img := [ R2!0 : k in [1..NC] ];
for j in [1..#U] do img[U[j]] := R2!FU.j; end for;
for j in [1..#rest] do img[rest[j]] := R2.j; end for;
Q2 := ideal< R2 | [ Evaluate(g, img) : g in Gens ] >;
if QuotientDimension(Q2) eq 1 then
    Ft := FU;
    pt := [ Ft!0 : k in [1..NC] ];
    for j in [1..#U] do pt[U[j]] := Ft.j; end for;
    for j in [1..#rest] do pt[rest[j]] := Ft!NormalForm(R2.j, Q2); end for;
    sImg := [ Ft!F.j : j in [1..m] ];
    zImg := Ft!z;
    params := [1..#U];
    need := dimQ;
    method := "RATIONAL";
end if;

// ---------- b) pure binomial prime with roots
GBQ := GroebnerBasis(Q);
if method eq "NONE" and forall{g : g in GBQ | #Monomials(g) le 2} and
   forall{g : g in GBQ | #Monomials(g) eq 2 or #[k : k in [1..NC] | Degree(g, c[k]) gt 0] eq 1} then
    dead := [ k : k in [1..NC] | exists{g : g in GBQ | #Monomials(g) eq 1 and Degree(g, c[k]) gt 0} ];
    live := [ k : k in [1..NC] | k notin dead ];
    bins := [ g : g in GBQ | #Monomials(g) eq 2 ];
    rows := []; avals := [];
    for g in bins do
        mons := Monomials(g); cf := Coefficients(g);
        Append(~rows, [ Degree(mons[1], c[k]) - Degree(mons[2], c[k]) : k in live ]);
        Append(~avals, -cf[2] / cf[1]);
    end for;
    if #rows eq 0 then
        r := 0; ds := []; vals := []; W := IdentityMatrix(Integers(), #live); U0 := [];
    else
        SmD, U0, W := SmithForm(Matrix(Integers(), #rows, #live, rows));
        r := Rank(SmD); ds := [ Integers()!SmD[i,i] : i in [1..r] ];
        vals := [ &*[ F | avals[j]^(Integers()!U0[i,j]) : j in [1..#rows] ] : i in [1..r] ];
    end if;
    L := #ds gt 0 select Lcm(ds) else 1;
    K1 := K; kroots := []; spows := [];
    ok := true;
    for i in [1..r] do
        v := vals[i];
        if m gt 0 then
            num := Numerator(v); den := Denominator(v);
            if #Terms(num) ne 1 or #Terms(den) ne 1 then ok := false; break; end if;
            Append(~spows, [ Degree(num, j) - Degree(den, j) : j in [1..m] ]);
            kap := K!(LeadingCoefficient(num) / LeadingCoefficient(den));
        else
            Append(~spows, []); kap := K!v;
        end if;
        X := PolynomialRing(K1).1;
        fac := Factorization(X^ds[i] - K1!kap);
        f := fac[1][1];
        for ff in fac do if Degree(ff[1]) lt Degree(f) then f := ff[1]; end if; end for;
        if Degree(f) eq 1 then Append(~kroots, -Coefficient(f, 0));
        else K1 := ext< K1 | f >; kroots := [ K1!x : x in kroots ]; Append(~kroots, K1.1); end if;
    end for;
    if ok then
        npar := #live - r;
        Ft := RationalFunctionField(K1, m + npar);
        sImg := [ Ft.j^L : j in [1..m] ];
        zImg := Ft!(K1!z);
        roots := [ Ft!kroots[i] * &*[ Ft | Ft.j^(spows[i][j] * L div ds[i]) : j in [1..m] ] : i in [1..r] ];
        pt := [ Ft!0 : k in [1..NC] ];
        for idx in [1..#live] do
            val := Ft!1;
            for i in [1..r] do val *:= roots[i]^(Integers()!W[idx, i]); end for;
            for j in [1..npar] do val *:= Ft.(m + j)^(Integers()!W[idx, r + j]); end for;
            pt[live[idx]] := val;
        end for;
        params := [1..m + npar];
        need := dimQ + m;
        method := "BINOMIAL";
    end if;
end if;

// ---------- c) toric solve + linear elimination
if method eq "NONE" then
    status, coeffOf, liveList, freeCount, kkCur, leftovers, torsionDi :=
        SolveComponentFull(GBQ, NC, F, R, label);
    if status eq "SOLVED" then
        Ft, coeffOfFt := GenericPointFromPairs(coeffOf, liveList, freeCount, kkCur);
        method := "TORIC";
    elif status eq "STUCK" then
        status, coeffOfFt, freeCount, Ft, _, _ :=
            ResolveResidualViaLinearTi(coeffOf, liveList, freeCount, kkCur, leftovers, NC, label);
        if status eq "SOLVED" then method := "TORIC_LINEAR"; end if;
    end if;
    if method ne "NONE" then
        pt := [ Ft!0 : k in [1..NC] ];
        for zz in liveList do pt[zz] := Ft!coeffOfFt[zz]; end for;
        sImg := [ Ft!F.j : j in [1..m] ];
        zImg := Ft!z;
        params := [1..freeCount];
        need := dimQ;
    end if;
end if;

// ---------- d) birational elimination in the c-coordinates (param_elim.m)
if method eq "NONE" then
    okE, Ft, pt, sImg, zImg, params, need, mE := ParamElim(Gens, NC, F, K, m, z, dimQ, label);
    if okE then method := mE; end if;
end if;

if method eq "NONE" then
    printf "VERDICT %o NO_POINT dim=%o (%.1os)\n", label, dimQ, Realtime(t0);
    quit;
end if;

// ---------- certificate
if m gt 0 then
    phiF := hom< F -> Ft | sImg >;
else
    phiF := func< x | Ft!x >;
end if;
evalR := func< g | &+[ Ft | phiF(Coefficients(g)[i]) *
          &*[ Ft | pt[k]^Degree(Monomials(g)[i], c[k]) : k in [1..NC] ] : i in [1..#Monomials(g)] ] >;
onQ := forall{g : g in GBQ | evalR(g) eq 0};
// BINOMIAL, ELIM: the stratum parameters are Ft variables too (s_j = u_j^L), so the
// Jacobian is taken of (s_1..s_m, c) and must have rank dim Q + m.
full := (method eq "BINOMIAL" or Position(method, "ELIM") eq 1) select [ sImg[j] : j in [1..m] ] cat pt else pt;
jac := #params eq 0 select 0 else
       Rank(Matrix(Ft, #params, #full, [ Derivative(full[k], params[i]) : k in [1..#full], i in [1..#params] ]));
if not onQ or jac ne need then
    printf "VERDICT %o UNCERTIFIED method=%o onQ=%o jac=%o need=%o (%.1os)\n", label, method, onQ, jac, need, Realtime(t0);
    quit;
end if;

// ---------- relation matrix, rank, Hilbert series
etaF := [ zImg^E[i] * &*[ Ft | sImg[j]^P[j][i] : j in [1..m] ] : i in [1..D] ];
Mg := ZeroMatrix(Ft, NR, D^2);
for t in Entries do Mg[t[1], t[2]] +:= pt[t[3]] * &*[ etaF[i]^t[4][i] : i in [1..D] ]; end for;
rk := Rank(Mg);
if rk ne NRel then
    printf "VERDICT %o %o method=%o rank=%o (%.1os)\n", label, rk lt NRel select "DEAD_LOW_RANK" else "IMPOSSIBLE_RANK", method, rk, Realtime(t0);
    quit;
end if;
Eg := EchelonForm(Mg);
FA := FreeAlgebra(Ft, D);
AssignNames(~FA, [ Sprintf("x%o", i) : i in [1..D] ]);
xs := [ FA.i : i in [1..D] ];
rels := [ &+[ FA | Eg[i,j] * xs[(j-1) div D + 1] * xs[(j-1) mod D + 1] : j in [1..D^2] | Eg[i,j] ne 0 ] : i in [1..NRel] ];
dims := []; verdict := "CANDIDATE";
if DoHilbert then
    for d in [3..8] do
        GB := GroebnerBasis(rels, d);
        act := GPD([ ElementToSequence(LeadingMonomial(g)) : g in GB ], d);
        ex := Binomial(d+D-1, D-1);
        Append(~dims, <d, act, ex>);
        printf "HILB %o degree %o dim %o expected %o (%.1os)\n", label, d, act, ex, Realtime(t0);
        if act gt ex then verdict := "DEAD_HILBERT"; break; end if;
        if act lt ex then verdict := "TOO_SMALL"; break; end if;
    end for;
end if;
printf "VERDICT %o %o method=%o dims=%o (%.1os)\n", label, verdict, method, dims, Realtime(t0);
if verdict ne "CANDIDATE" then quit; end if;
for rl in rels do printf "REL %o %o\n", label, rl; end for;
MM := 16;
NU0 := [ 1, 5, 5, 9 ];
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
    nuord := Min([ k : k in Divisors(2 * MM2) | forall{x : x in nc | x^k eq 1} ] cat [0]);
    printf "PFAM %o twist=%o nu'_const_order=%o nu'_s_exps=%o nondiag_pairs=%o\n", label, g, nuord, nE, #badl;
    for b in badl do printf "  BAD %o pair=%o locus=%o\n", label, b[1], b[2]; end for;
end for;
printf "PARAMDONE %o\n", label;
quit;
