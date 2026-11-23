load "SolvePipeline.m";
DoHilbert := false;
D := 4; NR := 16; NRel := 6;
StratumId := 120; Combo := "222"; CompId := 6;
N := 6; E := [5, 1, 3, 3]; P := []; NC := 22;
Words := [[3, 4, 3, 4],[3, 4, 4, 4],[3, 3, 4, 4],[3, 3, 3, 4],[2, 2, 2, 4],[2, 2, 2, 3],[1, 2, 1, 2],[1, 2, 4, 4],[1, 4, 2, 4],[1, 4, 4, 2],[1, 2, 3, 4],[1, 2, 4, 3],[1, 3, 2, 4],[1, 3, 4, 2],[1, 4, 2, 3],[1, 4, 3, 2],[1, 2, 3, 3],[1, 3, 2, 3],[1, 3, 3, 2],[1, 1, 2, 2],[1, 1, 1, 4],[1, 1, 1, 3]];
Entries := [<12,15,1,[0, 0, 0, 0]>,<15,12,1,[0, 0, 0, 1]>,<12,16,2,[0, 0, 0, 0]>,<16,12,2,[0, 0, 0, 1]>,<16,15,2,[0, 0, 0, 2]>,<15,16,2,[0, 0, 0, 3]>,<12,12,3,[0, 0, 0, 0]>,<16,11,3,[0, 0, 0, 1]>,<15,15,3,[0, 0, 0, 2]>,<11,16,3,[0, 0, 1, 2]>,<12,11,4,[0, 0, 0, 0]>,<15,11,4,[0, 0, 0, 1]>,<11,15,4,[0, 0, 1, 1]>,<11,12,4,[0, 0, 2, 1]>,<8,6,5,[0, 0, 0, 0]>,<14,6,5,[0, 0, 0, 1]>,<6,14,5,[0, 1, 0, 1]>,<6,8,5,[0, 2, 0, 1]>,<7,6,6,[0, 0, 0, 0]>,<10,6,6,[0, 0, 1, 0]>,<6,10,6,[0, 1, 1, 0]>,<6,7,6,[0, 2, 1, 0]>,<2,5,7,[0, 0, 0, 0]>,<5,2,7,[0, 1, 0, 0]>,<4,8,8,[0, 0, 0, 0]>,<16,2,8,[0, 0, 0, 1]>,<14,13,8,[0, 0, 0, 2]>,<5,16,8,[0, 1, 0, 2]>,<4,14,9,[0, 0, 0, 0]>,<14,4,9,[0, 0, 0, 1]>,<8,13,9,[0, 1, 0, 1]>,<13,8,9,[0, 1, 0, 2]>,<2,16,10,[0, 0, 0, 0]>,<8,4,10,[0, 1, 0, 0]>,<16,5,10,[0, 1, 0, 1]>,<13,14,10,[0, 1, 0, 2]>,<4,7,11,[0, 0, 0, 0]>,<15,2,11,[0, 0, 0, 1]>,<10,13,11,[0, 0, 1, 1]>,<5,12,11,[0, 1, 1, 1]>,<3,8,12,[0, 0, 0, 0]>,<12,2,12,[0, 0, 1, 0]>,<14,9,12,[0, 0, 1, 1]>,<5,15,12,[0, 1, 1, 1]>,<4,10,13,[0, 0, 0, 0]>,<14,3,13,[0, 0, 0, 1]>,<7,13,13,[0, 1, 0, 1]>,<9,8,13,[0, 1, 1, 1]>,<2,12,14,[0, 0, 0, 0]>,<8,3,14,[0, 1, 0, 0]>,<15,5,14,[0, 1, 0, 1]>,<9,14,14,[0, 1, 1, 1]>,<3,14,15,[0, 0, 0, 0]>,<10,4,15,[0, 0, 1, 0]>,<8,9,15,[0, 1, 1, 0]>,<13,7,15,[0, 1, 1, 1]>,<2,15,16,[0, 0, 0, 0]>,<7,4,16,[0, 1, 0, 0]>,<12,5,16,[0, 1, 1, 0]>,<13,10,16,[0, 1, 1, 1]>,<3,7,17,[0, 0, 0, 0]>,<11,2,17,[0, 0, 1, 0]>,<10,9,17,[0, 0, 2, 0]>,<5,11,17,[0, 1, 2, 0]>,<3,10,18,[0, 0, 0, 0]>,<10,3,18,[0, 0, 1, 0]>,<7,9,18,[0, 1, 1, 0]>,<9,7,18,[0, 1, 2, 0]>,<2,11,19,[0, 0, 0, 0]>,<7,3,19,[0, 1, 0, 0]>,<11,5,19,[0, 1, 1, 0]>,<9,10,19,[0, 1, 2, 0]>,<2,2,20,[0, 0, 0, 0]>,<6,1,20,[0, 1, 0, 0]>,<5,5,20,[0, 2, 0, 0]>,<1,6,20,[1, 2, 0, 0]>,<4,1,21,[0, 0, 0, 0]>,<13,1,21,[0, 0, 0, 1]>,<1,13,21,[1, 0, 0, 1]>,<1,4,21,[2, 0, 0, 1]>,<3,1,22,[0, 0, 0, 0]>,<9,1,22,[0, 0, 1, 0]>,<1,9,22,[1, 0, 1, 0]>,<1,3,22,[2, 0, 1, 0]>];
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
Gens := [ R | c[20], c[17]+(-z+1)*c[19], c[13]-z*c[14]-c[15]+z*c[16], c[12]+(-z+1)*c[16], c[11]+(-z+1)*c[14], c[8]+(-z+1)*c[10], c[4], c[3], c[2], c[1], c[19]*c[21]-(1/2)*c[14]*c[22]-(1/2)*c[16]*c[22], c[18]*c[21]-(1/2)*z*c[14]*c[22]-c[15]*c[22]+(1/2)*z*c[16]*c[22], c[15]*c[21]-z*c[16]*c[21]-c[9]*c[22]+z*c[10]*c[22], c[14]*c[21]+c[16]*c[21]-2*c[10]*c[22], c[6]*c[21]-c[5]*c[22], c[14]*c[18]+c[16]*c[18]-z*c[14]*c[19]-2*c[15]*c[19]+z*c[16]*c[19], c[10]*c[18]-c[9]*c[19], c[15]^2-2*z*c[15]*c[16]+(z-1)*c[16]^2-c[9]*c[18]+2*z*c[9]*c[19]+(-z+1)*c[10]*c[19], c[14]*c[15]-z*c[14]*c[16]+c[15]*c[16]-z*c[16]^2-2*c[9]*c[19]+2*z*c[10]*c[19], c[6]*c[15]-z*c[6]*c[16]-c[5]*c[18]+z*c[5]*c[19], c[14]^2+2*c[14]*c[16]+c[16]^2-4*c[10]*c[19], c[9]*c[14]-z*c[10]*c[14]-2*c[10]*c[15]+c[9]*c[16]+z*c[10]*c[16], c[6]*c[14]+c[6]*c[16]-2*c[5]*c[19], c[6]*c[10]-(1/2)*c[5]*c[14]-(1/2)*c[5]*c[16], c[6]*c[9]-(1/2)*z*c[5]*c[14]-c[5]*c[15]+(1/2)*z*c[5]*c[16] ];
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
// (#rest = 0: Q is the zero ideal, every coordinate free; QuotientDimension overflows there)
if #rest eq 0 or QuotientDimension(Q2) eq 1 then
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
// two-generator lemma on the relation SPACE (exact, generic point): a regular algebra has at most one relation in
// k<x_i, x_j>, i.e. dim R cap U(x)U = NRel - rank(Mg on the columns outside U(x)U) <= 1 for every pair.  (Stage B's
// M2TWO / two0 minors only cover rows structurally confined to the pair; see tg_filter.m.)
for pr in [ <a, b> : a in [1..D], b in [1..D] | a lt b ] do
    Wtg := [ (x-1)*D + y : x in [pr[1], pr[2]], y in [pr[1], pr[2]] ];
    dtg := NRel - Rank(Submatrix(Mg, [1..NR], [ j : j in [1..D^2] | not j in Wtg ]));
    if dtg ge 2 then
        printf "VERDICT %o DEAD_TWO_GENERATOR method=%o pair=%o confined_relations=%o (%.1os)\n", label, method, [pr[1], pr[2]], dtg, Realtime(t0);
        quit;
    end if;
end for;
// Hilbert series at the generic point, or -- when the point has more than
// MaxGenericParams free parameters (header, default: never) -- at a random
// integer specialisation of the parameters (and of s).  By upper
// semicontinuity, the expected dimension at ANY point proves generic <= expected.
// The random point is then reduced mod a prime p = 1 (mod N) (zeta -> an N-th
// root of unity in GF(p)): the rank of I_d can only drop mod p, so the expected
// dimension mod p still proves generic <= expected in characteristic 0.
if not assigned MaxGenericParams then MaxGenericParams := 10^6; end if;
function SpecFt(x, v1, v2, FF)
    // parameters of Ft first, then (RATIONAL/TORIC with m > 0) the s_j of F = FF
    y := Evaluate(Numerator(x), v1) / Evaluate(Denominator(x), v1);
    if #v2 gt 0 and Parent(y) cmpeq FF then
        sv := #v2 eq 1 select v2[1] else v2;
        y := Evaluate(Numerator(y), sv) / Evaluate(Denominator(y), sv);
    end if;
    return y;
end function;
HilbAt := "generic";
if #params gt MaxGenericParams then
    for attempt in [1..20] do
        v1 := [ Random([1..60]) * (-1)^Random([0,1]) : i in [1..#params] ];
        v2 := [ Random([1..60]) * (-1)^Random([0,1]) : j in [1..m] ];
        ok := true;
        try
            MgK := Matrix(NR, D^2, [ SpecFt(Mg[i,j], v1, v2, F) : i in [1..NR], j in [1..D^2] ]);
        catch err
            ok := false;
        end try;
        if not ok or Rank(MgK) ne NRel then continue; end if;
        HilbAt := Sprintf("random%o%o", v1, v2);
        if BaseRing(MgK) cmpeq K then
            pp := NextPrime(10^4 + Random([1..10^4]));
            while pp mod N ne 1 do pp := NextPrime(pp); end while;
            GFp := GF(pp); rt := PrimitiveElement(GFp)^((pp - 1) div N);
            toP := func< x | &+[ GFp | GFp!cf[i] * rt^(i-1) : i in [1..#cf] ] where cf is Eltseq(K!x) >;
            try
                MgP := Matrix(GFp, NR, D^2, [ toP(MgK[i,j]) : i in [1..NR], j in [1..D^2] ]);
                if Rank(MgP) eq NRel then MgK := MgP; HilbAt cat:= Sprintf("_mod%o", pp); end if;
            catch err
                ;
            end try;
        end if;
        break;
    end for;
    error if HilbAt eq "generic", "no good random specialisation";
    Eg := EchelonForm(MgK);
    FA := FreeAlgebra(BaseRing(MgK), D);
else
    Eg := EchelonForm(Mg);
    FA := FreeAlgebra(Ft, D);
end if;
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
printf "VERDICT %o %o method=%o dims=%o%o (%.1os)\n", label, verdict, method, dims,
    HilbAt eq "generic" select "" else " hilbert_at=" cat HilbAt, Realtime(t0);
if verdict ne "CANDIDATE" then quit; end if;
for rl in rels do printf "REL %o %o\n", label, rl; end for;

// ---------- moduli: centraliser of eta acting on the potential
omega := AssociativeArray();
for k in [1..NC] do
    w := Words[k]; coef := Ft!1;
    for step in [1..D] do
        if IsDefined(omega, w) then break; end if;
        omega[w] := pt[k] * coef;
        coef *:= etaF[w[D]];
        w := [w[D]] cat w[1..D-1];
    end for;
end for;
cent := [ <a, b> : a, b in [1..D] | etaF[a] eq etaF[b] ];
vecs := [];
for ab in cent do
    a, b := Explode(ab);
    act := AssociativeArray();
    for w in Keys(omega) do
        for p in [1..D] do
            if w[p] eq b then
                w2 := w; w2[p] := a;
                act[w2] := (IsDefined(act, w2) select act[w2] else Ft!0) + omega[w];
            end if;
        end for;
    end for;
    Append(~vecs, [ IsDefined(act, Words[k]) select act[Words[k]] else Ft!0 : k in [1..NC] ]);
end for;
Append(~vecs, pt);
orbit := Rank(Matrix(Ft, #vecs, NC, &cat vecs)) - 1;
fibdim := dimQ - 1;
printf "MODULI %o fibre_dim=%o centraliser_dim=%o orbit_dim=%o moduli=%o family_dim=%o\n",
    label, fibdim, #cent, orbit, fibdim - orbit, fibdim - orbit + m;
printf "DONE %o (%.1os)\n", label, Realtime(t0);
TWT := 7/3;
// ---- UNIPOTENT TWIST block (final1122 item 2): over Ft (generic point, exact) compute Der(A)_0 =
// { X : (X(x)1 + 1(x)X) R in R }, take its trace-free part N (must be nilpotent, N^2 = 0), G = exp(TWT N) = 1 + TWT N,
// and replace A by its Zhang twist A^G: relations sum c_ab x_a G^-1(x_b).  Coefficient rows v (index (a-1)D+b) transform
// as v -> v Transpose(Kron(I, G^-1)).  Asserts: G is an automorphism ((G(x)G) R = R).
IdF := IdentityMatrix(Ft, D);
Ann := KernelMatrix(Transpose(Mg));                 // rows y with Mg y^T = 0
cols := [];
for p, q in [1..D] do
    Ep := ZeroMatrix(Ft, D, D); Ep[p, q] := 1;
    KX := KroneckerProduct(Ep, IdF) + KroneckerProduct(IdF, Ep);
    Append(~cols, Eltseq(Mg * Transpose(KX) * Transpose(Ann)));
end for;
DerK := KernelMatrix(Matrix(Ft, cols));
printf "UTWIST %o dim Der(A)_0 over Ft = %o\n", label, Nrows(DerK);
Nm := ZeroMatrix(Ft, D, D); found := false;
for k in [1..Nrows(DerK)] do
    X := Matrix(Ft, D, D, Eltseq(DerK[k]));
    X0 := X - ScalarMatrix(Ft, D, Trace(X) / D);
    if not IsZero(X0) then Nm := X0; found := true; break; end if;
end for;
assert found and IsZero(Nm^2);
printf "UTWIST %o N = %o (N^2 = 0)\n", label, Eltseq(Nm);
G := IdF + Ft!TWT * Nm; Gi := IdF - Ft!TWT * Nm;
Mg2 := Mg * Transpose(KroneckerProduct(G, G));
twaut := Rank(VerticalJoin(Mg, Mg2)) eq Rank(Mg);
printf "UTWIST %o t=%o automorphism=%o\n", label, TWT, twaut;
assert twaut;
Mg := Mg * Transpose(KroneckerProduct(IdF, Gi));
Eg := EchelonForm(Mg);
printf "UTWIST %o twisted relation matrix rank %o\n", label, Rank(Mg);
KMSEED := 1; KMDEG := 17;
// ---- stage KM: KOSZUL certificate via the Koszul complex at one point (appended to the stage-C part of a stage-K or
// stageRC _KS job, like stageHp_tail.m; make_stageKM.sh J SEED).  For NOT_PBW candidates (A^! Frobenius with
// H = (1+t)^D at the generic point, from stage K).
// Claim: if at ONE point p of the family (every level of Ft specialised at random integers) dim W_i(p) = dim W_i(generic)
// and the Koszul complex K(A_p) = A_p (x) W_i is exact, then the generic A is Koszul (induction on the internal degree:
// ranks of the Koszul differentials are lower semicontinuous, the terms are bundles near p, A_n = coker d_2), hence
// AS-regular (Smith: Koszul + A^! Frobenius; gldim D, polynomial growth).
// Exactness at p, in ALL degrees: a monomial order (letters permuted by pi, deglex) with a finite complete GB of A_p,
// and finite complete GBs of the left submodules im d_i of A_p (x) W_{i-1} (i = 2..D), encoded as two-sided ideals of
// k<x, e_1..e_m> + (e_s x_k, e_s e_t); complete because every GB element has degree <= md and the GB was computed to
// degree KMDEG >= 2 md - 1 (all overlaps).  The leading words (KMTIP lines) determine all Hilbert series; the exactness
// identities are checked by koszul_exact.py (automaton counts, recurrence bound) -> KOSZUL_COMPLEX_EXACT.
if not assigned KMSEED then KMSEED := 1; end if;
if not assigned KMDEG then KMDEG := 11; end if;
if not assigned HPRANGE then HPRANGE := 50; end if;
tS := Realtime();
SetSeed(KMSEED);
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
        error if d eq 0, "KM: specialisation hits a denominator (change KMSEED)";
        x := Evaluate(Numerator(x), vals[lev]) / d;
        lev +:= 1;
    end while;
    return KK!x;
end function;
Es :=Matrix(KK, [ [ Spec(Eg[i, j]) : j in [1..D^2] ] : i in [1..NRel] ]);
if Rank(Es) lt NRel then printf "KMVERDICT %o RANK_DROP seed=%o\n", label, KMSEED; quit; end if;
// KMM (optional D x D integer matrix): change of basis x = KMM y before everything else (Koszulity is basis-free)
if assigned KMM then Es := EchelonForm(Es * KroneckerProduct(Matrix(KK, KMM), Matrix(KK, KMM))); end if;
// KMOP: work with A^op (Koszul iff A is): reverse every word
if assigned KMOP and KMOP then Es := Matrix(KK, NRel, D^2, [ [ Es[r, ((j-1) mod D)*D + (j-1) div D + 1] : j in [1..D^2] ] : r in [1..NRel] ]); end if;
W := [* IdentityMatrix(KK, D), EchelonForm(Es) *];
for i in [3..D] do
    Wp := W[i-1];
    L := KroneckerProduct(Wp, IdentityMatrix(KK, D));
    Rr := KroneckerProduct(IdentityMatrix(KK, D), Wp);
    Append(~W, EchelonForm(BasisMatrix(RowSpace(L) meet RowSpace(Rr))));
end for;
printf "KMDUAL %o %o seed=%o\n", label, [ Nrows(W[i]) : i in [1..D] ], KMSEED;
if [ Nrows(W[i]) : i in [1..D] ] ne [ Binomial(D, i) : i in [1..D] ] then
    printf "KMVERDICT %o DUAL_WRONG_AT_POINT seed=%o\n", label, KMSEED; quit;
end if;
// w in W_i = sum_k e_k (x) c_k(w), c_k(w) in W_{i-1} (coordinates in the basis W[i-1])
function Comp(i)
    res := [];
    for r in [1..Nrows(W[i])] do
        Append(~res, [ Solution(W[i-1], Vector(KK, [ W[i][r, (k-1)*D^(i-1) + j] : j in [1..D^(i-1)] ])) : k in [1..D] ]);
    end for;
    return res;
end function;
Cs := [* [] *] cat [* Comp(i) : i in [2..D] *];
// GBs for letter order pi (x_k -> letter k^pi; letter 1 largest, e's smallest); false if one is not complete
function KMGBs(pi)
    out := [* *];
    for i in [1..D] do
        m := (i eq 1) select 0 else Nrows(W[i-1]);
        FQ := FreeAlgebra(KK, D + m);
        X := [ FQ.(k^pi) : k in [1..D] ];
        E := [ FQ.(D + s) : s in [1..m] ];
        rels := [ &+[ FQ | Es[r,j] * X[(j-1) div D + 1] * X[(j-1) mod D + 1] : j in [1..D^2] | Es[r,j] ne 0 ] : r in [1..NRel] ];
        rels cat:= [ e * FQ.k : k in [1..D+m], e in E ];
        if i ge 2 then
            C := Cs[i];
            rels cat:= [ &+[ FQ | C[r][k][s] * X[k] * E[s] : k in [1..D], s in [1..m] | C[r][k][s] ne 0 ] : r in [1..#C] ];
        end if;
        GB := GroebnerBasis(rels, KMDEG);
        md := Max([ Degree(g) : g in GB ]);
        if 2*md - 1 gt KMDEG then return false, Sprintf("i=%o maxdeg=%o", i, md), out; end if;
        Append(~out, <i, m, [ ElementToSequence(LeadingMonomial(g)) : g in GB ]>);
    end for;
    return true, "", out;
end function;
found := false;
for pi in Sym(D) do
    ok, why, out := KMGBs(pi);
    printf "KMORDER %o %o complete=%o %o (%.1os)\n", label, [ k^pi : k in [1..D] ], ok, why, Realtime(tS);
    if ok then
        for t in out do for w in t[3] do printf "KMTIP %o %o\n", t[1], w; end for; end for;
        printf "KMVERDICT %o FINITE_GB order=%o op=%o seed=%o (%.1os)\n", label, [ k^pi : k in [1..D] ], assigned KMOP and KMOP, KMSEED, Realtime(tS);
        found := true; break;
    end if;
end for;
if not found then printf "KMVERDICT %o NO_FINITE_GB seed=%o (%.1os)\n", label, KMSEED, Realtime(tS); end if;
quit;
