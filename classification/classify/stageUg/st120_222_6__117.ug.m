load "SolvePipeline.m";
DoHilbert := false;
D := 4; NR := 16; NRel := 6;
StratumId := 120; Combo := "222"; CompId := 6;
N := 12; E := [10, 2, 6, 6]; P := []; NC := 22;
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
Gens := [ R | c[20], c[17]+(-(z^2)+1)*c[19], c[13]-(z^2)*c[14]-c[15]+(z^2)*c[16], c[12]+(-(z^2)+1)*c[16], c[11]+(-(z^2)+1)*c[14], c[8]+(-(z^2)+1)*c[10], c[4], c[3], c[2], c[1], c[19]*c[21]-(1/2)*c[14]*c[22]-(1/2)*c[16]*c[22], c[18]*c[21]-(1/2)*(z^2)*c[14]*c[22]-c[15]*c[22]+(1/2)*(z^2)*c[16]*c[22], c[15]*c[21]-(z^2)*c[16]*c[21]-c[9]*c[22]+(z^2)*c[10]*c[22], c[14]*c[21]+c[16]*c[21]-2*c[10]*c[22], c[6]*c[21]-c[5]*c[22], c[14]*c[18]+c[16]*c[18]-(z^2)*c[14]*c[19]-2*c[15]*c[19]+(z^2)*c[16]*c[19], c[10]*c[18]-c[9]*c[19], c[15]^2-2*(z^2)*c[15]*c[16]+((z^2)-1)*c[16]^2-c[9]*c[18]+2*(z^2)*c[9]*c[19]+(-(z^2)+1)*c[10]*c[19], c[14]*c[15]-(z^2)*c[14]*c[16]+c[15]*c[16]-(z^2)*c[16]^2-2*c[9]*c[19]+2*(z^2)*c[10]*c[19], c[6]*c[15]-(z^2)*c[6]*c[16]-c[5]*c[18]+(z^2)*c[5]*c[19], c[14]^2+2*c[14]*c[16]+c[16]^2-4*c[10]*c[19], c[9]*c[14]-(z^2)*c[10]*c[14]-2*c[10]*c[15]+c[9]*c[16]+(z^2)*c[10]*c[16], c[6]*c[14]+c[6]*c[16]-2*c[5]*c[19], c[6]*c[10]-(1/2)*c[5]*c[14]-(1/2)*c[5]*c[16], c[6]*c[9]-(1/2)*(z^2)*c[5]*c[14]-c[5]*c[15]+(1/2)*(z^2)*c[5]*c[16] ];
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
// ---- target stratum 117
StratumB := 117; NB := 12; EB := [5, 1, 9, 9]; PB := [];
NCB := 20; WordsB := [[3, 4, 4, 4],[3, 3, 4, 4],[3, 3, 3, 4],[2, 2, 2, 4],[2, 2, 2, 3],[1, 2, 4, 4],[1, 4, 2, 4],[1, 4, 4, 2],[1, 2, 3, 4],[1, 2, 4, 3],[1, 3, 2, 4],[1, 3, 4, 2],[1, 4, 2, 3],[1, 4, 3, 2],[1, 2, 3, 3],[1, 3, 2, 3],[1, 3, 3, 2],[1, 1, 2, 2],[1, 1, 1, 4],[1, 1, 1, 3]];
mB0 := #PB;
if mB0 gt 0 then FB := RationalFunctionField(K, mB0); else FB := K; end if;
sB1 := mB0 ge 1 select FB.1 else FB!1; sB2 := mB0 ge 2 select FB.2 else FB!1; sB3 := mB0 ge 3 select FB.3 else FB!1;
RB<[cB]> := PolynomialRing(FB, NCB);
zB := z^1;
OthersB := [*
  <"st117_222_19", "CANDIDATE", [ RB | cB[20], cB[19], cB[18], cB[15]+(-zB^2-zB+1)*cB[16]+(zB^3-zB)*cB[17], cB[10]+(-zB^2+1)*cB[11]+(zB^3-zB)*cB[12]-zB*cB[13], cB[9]-zB*cB[11]+(-zB^2+1)*cB[13]+(zB^3-zB)*cB[14], cB[6]+(-zB^2-zB+1)*cB[7]+(zB^3-zB)*cB[8], cB[14]*cB[16]+(-(1/2)*zB^3-1/2)*cB[11]*cB[17]+((1/2)*zB^2+(1/2)*zB-1/2)*cB[12]*cB[17]+((1/2)*zB^3-1/2)*cB[13]*cB[17]+(-(1/2)*zB^2-(1/2)*zB+1/2)*cB[14]*cB[17], cB[12]*cB[16]+((1/2)*zB^3-1/2)*cB[11]*cB[17]+(-(1/2)*zB^2-(1/2)*zB+1/2)*cB[12]*cB[17]+(-(1/2)*zB^3-1/2)*cB[13]*cB[17]+((1/2)*zB^2+(1/2)*zB-1/2)*cB[14]*cB[17], cB[8]*cB[16]-cB[7]*cB[17], cB[12]*cB[13]-zB*cB[12]*cB[14]-zB^3*cB[13]*cB[14]+(zB^2-1)*cB[14]^2+(zB^3-1)*cB[7]*cB[17]+(-zB^2+zB+1)*cB[8]*cB[17], cB[11]*cB[13]-zB*cB[11]*cB[14]+(-zB^2+1)*cB[13]*cB[14]+(zB^3-zB)*cB[14]^2-cB[7]*cB[16]+(zB^2+zB-1)*cB[7]*cB[17]+(-zB^3+zB)*cB[8]*cB[17], cB[5]*cB[13]-zB*cB[5]*cB[14]-cB[4]*cB[16]+zB*cB[4]*cB[17], cB[3]*cB[13]-zB*cB[3]*cB[14]+((1/2)*zB^3-1/2)*cB[2]*cB[16]+(-(1/2)*zB^2+(1/2)*zB+1/2)*cB[2]*cB[17], cB[2]*cB[13]-zB*cB[2]*cB[14]+(zB^3-1)*cB[1]*cB[16]+(-zB^2+zB+1)*cB[1]*cB[17], cB[12]^2+cB[14]^2-2*cB[8]*cB[17], cB[11]*cB[12]+zB^3*cB[11]*cB[14]+(-zB^2+1)*cB[12]*cB[14]+zB*cB[14]^2+(-zB^3-1)*cB[7]*cB[17]+(zB^2-zB-1)*cB[8]*cB[17], cB[7]*cB[12]-zB*cB[8]*cB[12]+(-zB^3-1)*cB[8]*cB[13]+zB^3*cB[7]*cB[14]+zB*cB[8]*cB[14], cB[5]*cB[12]+zB^3*cB[5]*cB[14]+(-zB^3-1)*cB[4]*cB[17], cB[3]*cB[12]+zB^3*cB[3]*cB[14]-cB[2]*cB[17], cB[2]*cB[12]+zB^3*cB[2]*cB[14]-2*cB[1]*cB[17], cB[8]*cB[11]-zB*cB[8]*cB[12]-zB^3*cB[8]*cB[13]+(zB^3-1)*cB[7]*cB[14]+zB*cB[8]*cB[14], cB[5]*cB[8]+(-(1/2)*zB^3-1/2)*cB[4]*cB[12]+((1/2)*zB^3-1/2)*cB[4]*cB[14], cB[3]*cB[8]+zB^3*cB[2]*cB[14]-cB[1]*cB[17], cB[2]*cB[8]-cB[1]*cB[12]+zB^3*cB[1]*cB[14], cB[5]*cB[7]-cB[4]*cB[11]+(-(1/2)*zB^2+(1/2)*zB+1/2)*cB[4]*cB[12]+((1/2)*zB^2-(1/2)*zB-1/2)*cB[4]*cB[14], cB[3]*cB[7]+((1/2)*zB^3-1/2)*cB[2]*cB[11]+((1/2)*zB^2-(1/2)*zB-1/2)*cB[2]*cB[14]+(-zB^2+1)*cB[1]*cB[17], cB[2]*cB[7]+(zB^3-1)*cB[1]*cB[11]+(-zB^2+1)*cB[1]*cB[12]+(zB^2-1)*cB[1]*cB[14], cB[3]*cB[4]+((1/2)*zB^3-1/2)*cB[2]*cB[5], cB[2]*cB[4]+(zB^3-1)*cB[1]*cB[5], cB[2]^2-2*cB[1]*cB[3], cB[8]*cB[13]^2+(-zB^3-1)*cB[7]*cB[13]*cB[14]+(zB^2-zB-1)*cB[8]*cB[13]*cB[14]+(zB^2+zB-1)*cB[7]*cB[14]^2+(-zB^3+zB)*cB[8]*cB[14]^2+zB^3*cB[7]^2*cB[17]+(-2*zB^2+2)*cB[7]*cB[8]*cB[17]+(zB^3-zB)*cB[8]^2*cB[17] ]>,
  <"st117_222_20", "CANDIDATE", [ RB | cB[18], cB[15]+(zB^2+zB-1)*cB[16]+(zB^3-zB)*cB[17], cB[10]+(zB^2-1)*cB[11]+(zB^3-zB)*cB[12]+zB*cB[13], cB[9]+zB*cB[11]+(zB^2-1)*cB[13]+(zB^3-zB)*cB[14], cB[6]+(zB^2+zB-1)*cB[7]+(zB^3-zB)*cB[8], cB[5], cB[4], cB[17]*cB[19]+((1/2)*zB^3-1/2)*cB[12]*cB[20]+(-(1/2)*zB^3-1/2)*cB[14]*cB[20], cB[16]*cB[19]+(-(1/2)*zB^2+(1/2)*zB+1/2)*cB[12]*cB[20]-cB[13]*cB[20]+((1/2)*zB^2-(1/2)*zB-1/2)*cB[14]*cB[20], cB[12]*cB[19]-zB^3*cB[14]*cB[19]+(zB^3-1)*cB[8]*cB[20], cB[11]*cB[19]+(zB^2-1)*cB[14]*cB[19]-cB[7]*cB[20]+(-zB^2+1)*cB[8]*cB[20], cB[3]*cB[19]+((1/2)*zB^3-1/2)*cB[2]*cB[20], cB[2]*cB[19]+(zB^3-1)*cB[1]*cB[20], cB[14]*cB[16]+(-(1/2)*zB^3-1/2)*cB[11]*cB[17]+(-(1/2)*zB^2-(1/2)*zB+1/2)*cB[12]*cB[17]+((1/2)*zB^3-1/2)*cB[13]*cB[17]+((1/2)*zB^2+(1/2)*zB-1/2)*cB[14]*cB[17], cB[12]*cB[16]+((1/2)*zB^3-1/2)*cB[11]*cB[17]+((1/2)*zB^2+(1/2)*zB-1/2)*cB[12]*cB[17]+(-(1/2)*zB^3-1/2)*cB[13]*cB[17]+(-(1/2)*zB^2-(1/2)*zB+1/2)*cB[14]*cB[17], cB[8]*cB[16]-cB[7]*cB[17], cB[12]*cB[13]+zB*cB[12]*cB[14]-zB^3*cB[13]*cB[14]+(-zB^2+1)*cB[14]^2+(zB^3-1)*cB[7]*cB[17]+(zB^2-zB-1)*cB[8]*cB[17], cB[11]*cB[13]+zB*cB[11]*cB[14]+(zB^2-1)*cB[13]*cB[14]+(zB^3-zB)*cB[14]^2-cB[7]*cB[16]+(-zB^2-zB+1)*cB[7]*cB[17]+(-zB^3+zB)*cB[8]*cB[17], cB[3]*cB[13]+zB*cB[3]*cB[14]+((1/2)*zB^3-1/2)*cB[2]*cB[16]+((1/2)*zB^2-(1/2)*zB-1/2)*cB[2]*cB[17], cB[2]*cB[13]+zB*cB[2]*cB[14]+(zB^3-1)*cB[1]*cB[16]+(zB^2-zB-1)*cB[1]*cB[17], cB[12]^2+cB[14]^2-2*cB[8]*cB[17], cB[11]*cB[12]+zB^3*cB[11]*cB[14]+(zB^2-1)*cB[12]*cB[14]-zB*cB[14]^2+(-zB^3-1)*cB[7]*cB[17]+(-zB^2+zB+1)*cB[8]*cB[17], cB[7]*cB[12]+zB*cB[8]*cB[12]+(-zB^3-1)*cB[8]*cB[13]+zB^3*cB[7]*cB[14]-zB*cB[8]*cB[14], cB[3]*cB[12]+zB^3*cB[3]*cB[14]-cB[2]*cB[17], cB[2]*cB[12]+zB^3*cB[2]*cB[14]-2*cB[1]*cB[17], cB[8]*cB[11]+zB*cB[8]*cB[12]-zB^3*cB[8]*cB[13]+(zB^3-1)*cB[7]*cB[14]-zB*cB[8]*cB[14], cB[3]*cB[8]+zB^3*cB[2]*cB[14]-cB[1]*cB[17], cB[2]*cB[8]-cB[1]*cB[12]+zB^3*cB[1]*cB[14], cB[3]*cB[7]+((1/2)*zB^3-1/2)*cB[2]*cB[11]+(-(1/2)*zB^2+(1/2)*zB+1/2)*cB[2]*cB[14]+(zB^2-1)*cB[1]*cB[17], cB[2]*cB[7]+(zB^3-1)*cB[1]*cB[11]+(zB^2-1)*cB[1]*cB[12]+(-zB^2+1)*cB[1]*cB[14], cB[2]^2-2*cB[1]*cB[3], cB[8]*cB[13]*cB[19]+(-zB^3-1)*cB[7]*cB[14]*cB[19]+(-zB^2+1)*cB[8]*cB[14]*cB[19]+zB^3*cB[7]*cB[8]*cB[20]+(zB^2-1)*cB[8]^2*cB[20], cB[8]*cB[13]^2+(-zB^3-1)*cB[7]*cB[13]*cB[14]+(-zB^2+zB+1)*cB[8]*cB[13]*cB[14]+(-zB^2-zB+1)*cB[7]*cB[14]^2+(-zB^3+zB)*cB[8]*cB[14]^2+zB^3*cB[7]^2*cB[17]+(2*zB^2-2)*cB[7]*cB[8]*cB[17]+(zB^3-zB)*cB[8]^2*cB[17] ]>,
  <"st117_222_25", "CANDIDATE", [ RB | cB[20], cB[19], cB[18], cB[5], cB[4], cB[3], cB[2], cB[1], cB[12]*cB[16]+cB[14]*cB[16]-cB[11]*cB[17]-cB[13]*cB[17], cB[8]*cB[16]-cB[7]*cB[17], cB[14]*cB[15]-cB[10]*cB[17], cB[12]*cB[15]-cB[9]*cB[17], cB[11]*cB[15]+cB[13]*cB[15]-cB[9]*cB[16]-cB[10]*cB[16], cB[8]*cB[15]-cB[6]*cB[17], cB[7]*cB[15]-cB[6]*cB[16], cB[11]*cB[13]-cB[9]*cB[14]-cB[7]*cB[16]+cB[6]*cB[17], cB[10]*cB[12]-cB[9]*cB[14], cB[8]*cB[11]-cB[7]*cB[12]+cB[8]*cB[13]-cB[7]*cB[14], cB[8]*cB[10]-cB[6]*cB[14], cB[8]*cB[9]-cB[6]*cB[12], cB[7]*cB[9]+cB[7]*cB[10]-cB[6]*cB[11]-cB[6]*cB[13], cB[9]*cB[14]*cB[16]+cB[10]*cB[14]*cB[16]-cB[10]*cB[11]*cB[17]-cB[10]*cB[13]*cB[17], cB[6]*cB[14]*cB[16]-cB[7]*cB[10]*cB[17], cB[13]^2*cB[15]-cB[9]*cB[13]*cB[16]-cB[10]*cB[13]*cB[16]+cB[6]*cB[16]^2+cB[9]*cB[10]*cB[17]-cB[6]*cB[15]*cB[17], cB[7]*cB[12]*cB[13]-cB[8]*cB[13]^2-cB[6]*cB[12]*cB[14]+cB[7]*cB[13]*cB[14]-cB[7]^2*cB[17]+cB[6]*cB[8]*cB[17] ]>,
  <"st117_222_26", "CANDIDATE", [ RB | cB[20], cB[19], cB[18], cB[3], cB[2], cB[1], cB[12]*cB[16]+cB[14]*cB[16]-cB[11]*cB[17]-cB[13]*cB[17], cB[8]*cB[16]-cB[7]*cB[17], cB[14]*cB[15]-cB[10]*cB[17], cB[13]*cB[15]-cB[9]*cB[16]+zB*cB[11]*cB[16]-zB*cB[13]*cB[16]+zB^2*cB[14]*cB[16]+zB*cB[9]*cB[17]-zB*cB[10]*cB[17]-zB^2*cB[11]*cB[17], cB[12]*cB[15]-cB[9]*cB[17], cB[11]*cB[15]-cB[10]*cB[16]-zB*cB[11]*cB[16]+zB*cB[13]*cB[16]-zB^2*cB[14]*cB[16]-zB*cB[9]*cB[17]+zB*cB[10]*cB[17]+zB^2*cB[11]*cB[17], cB[8]*cB[15]-cB[6]*cB[17], cB[7]*cB[15]-cB[6]*cB[16], cB[12]*cB[13]+(zB^3-zB)*cB[9]*cB[14]+cB[11]*cB[14]-zB*cB[12]*cB[14]+(-zB^3+zB)*cB[6]*cB[17]-2*cB[7]*cB[17]+zB*cB[8]*cB[17], cB[11]*cB[13]-cB[9]*cB[14]-cB[7]*cB[16]+cB[6]*cB[17], cB[10]*cB[13]-zB*cB[13]^2-zB*cB[10]*cB[14]+zB^2*cB[13]*cB[14]-cB[6]*cB[16]+zB*cB[7]*cB[16]+zB*cB[6]*cB[17]-zB^2*cB[7]*cB[17], cB[5]*cB[13]-zB*cB[5]*cB[14]-cB[4]*cB[16]+zB*cB[4]*cB[17], cB[10]*cB[12]-cB[9]*cB[14], cB[9]*cB[11]-zB*cB[11]^2-zB*cB[9]*cB[12]+zB^2*cB[11]*cB[12]-cB[6]*cB[16]+zB*cB[7]*cB[16]+zB*cB[6]*cB[17]-zB^2*cB[7]*cB[17], cB[8]*cB[11]-cB[7]*cB[12]+cB[8]*cB[13]-cB[7]*cB[14], cB[9]*cB[10]-zB*cB[10]*cB[11]-zB*cB[9]*cB[13]+zB^2*cB[9]*cB[14]-cB[6]*cB[15]+2*zB*cB[6]*cB[16]-zB^2*cB[6]*cB[17], cB[8]*cB[10]-cB[6]*cB[14], cB[7]*cB[10]-cB[6]*cB[11]+zB*cB[7]*cB[11]+zB*cB[6]*cB[12]-zB^2*cB[7]*cB[12]-zB*cB[7]*cB[13]+zB^2*cB[8]*cB[13]-zB*cB[6]*cB[14], cB[8]*cB[9]-cB[6]*cB[12], cB[7]*cB[9]-zB*cB[7]*cB[11]-zB*cB[6]*cB[12]+zB^2*cB[7]*cB[12]-cB[6]*cB[13]+zB*cB[7]*cB[13]-zB^2*cB[8]*cB[13]+zB*cB[6]*cB[14], cB[5]*cB[9]-zB*cB[5]*cB[11]-cB[4]*cB[15]+zB*cB[4]*cB[16], cB[5]*cB[7]-zB*cB[5]*cB[8]-cB[4]*cB[11]+zB*cB[4]*cB[12], cB[5]*cB[6]-zB^2*cB[5]*cB[8]-cB[4]*cB[10]-zB*cB[4]*cB[11]+zB^2*cB[4]*cB[12]+zB*cB[4]*cB[13], cB[10]*cB[14]*cB[16]+zB*cB[11]*cB[14]*cB[16]-zB*cB[13]*cB[14]*cB[16]+zB^2*cB[14]^2*cB[16]-cB[10]*cB[11]*cB[17]+zB*cB[9]*cB[14]*cB[17]-zB*cB[10]*cB[14]*cB[17]-zB^2*cB[11]*cB[14]*cB[17], cB[9]*cB[14]*cB[16]-zB*cB[11]*cB[14]*cB[16]+zB*cB[13]*cB[14]*cB[16]-zB^2*cB[14]^2*cB[16]-zB*cB[13]^2*cB[17]-zB*cB[9]*cB[14]*cB[17]+zB^2*cB[11]*cB[14]*cB[17]+zB^2*cB[13]*cB[14]*cB[17]-cB[6]*cB[16]*cB[17]+zB*cB[7]*cB[16]*cB[17]+zB*cB[6]*cB[17]^2-zB^2*cB[7]*cB[17]^2, cB[6]*cB[14]*cB[16]-cB[6]*cB[11]*cB[17]+zB*cB[7]*cB[11]*cB[17]+zB*cB[6]*cB[12]*cB[17]-zB^2*cB[7]*cB[12]*cB[17]-zB*cB[7]*cB[13]*cB[17]+zB^2*cB[8]*cB[13]*cB[17]-zB*cB[6]*cB[14]*cB[17], cB[8]*cB[13]^2+(zB^3-zB)*cB[6]*cB[13]*cB[14]-zB*cB[8]*cB[13]*cB[14]+cB[6]*cB[14]^2+(-zB^3+zB)*cB[6]*cB[7]*cB[17]-cB[7]^2*cB[17]-cB[6]*cB[8]*cB[17]+zB*cB[7]*cB[8]*cB[17], cB[6]*cB[11]*cB[12]-zB*cB[7]*cB[11]*cB[12]-zB*cB[6]*cB[12]^2+zB^2*cB[7]*cB[12]^2-zB*cB[7]*cB[11]*cB[14]+2*zB^2*cB[7]*cB[12]*cB[14]-zB^3*cB[8]*cB[12]*cB[14]-zB^2*cB[8]*cB[13]*cB[14]+zB^2*cB[7]*cB[14]^2-cB[6]*cB[7]*cB[17]+2*zB*cB[7]^2*cB[17]+zB*cB[6]*cB[8]*cB[17]-3*zB^2*cB[7]*cB[8]*cB[17]+zB^3*cB[8]^2*cB[17], cB[6]*cB[7]*cB[12]-zB*cB[7]^2*cB[12]-zB*cB[6]*cB[8]*cB[12]+zB^2*cB[7]*cB[8]*cB[12]-cB[6]*cB[8]*cB[13]+2*zB*cB[7]*cB[8]*cB[13]-zB^2*cB[8]^2*cB[13]-zB*cB[7]^2*cB[14]+zB*cB[6]*cB[8]*cB[14], cB[5]^2*cB[8]-cB[4]*cB[5]*cB[12]-cB[4]*cB[5]*cB[14]+cB[4]^2*cB[17] ]>,
  <"st117_222_27", "CANDIDATE", [ RB | cB[18], cB[5], cB[4], cB[3], cB[2], cB[1], cB[16]*cB[19]+(zB^2-1)*cB[17]*cB[19]+(-zB^2+1)*cB[12]*cB[20]-cB[13]*cB[20], cB[15]*cB[19]+zB^2*cB[17]*cB[19]-cB[10]*cB[20]+(-zB^2+1)*cB[11]*cB[20]-zB^2*cB[12]*cB[20]+(zB^2-1)*cB[13]*cB[20], cB[11]*cB[19]+(zB^2-1)*cB[14]*cB[19]-cB[7]*cB[20]+(-zB^2+1)*cB[8]*cB[20], cB[9]*cB[19]+(zB^2-1)*cB[13]*cB[19]-cB[6]*cB[20]+(-zB^2+1)*cB[7]*cB[20], cB[12]*cB[16]+cB[14]*cB[16]-cB[11]*cB[17]-cB[13]*cB[17], cB[8]*cB[16]-cB[7]*cB[17], cB[14]*cB[15]-cB[10]*cB[17], cB[13]*cB[15]-cB[10]*cB[16]+(-zB^2+1)*cB[11]*cB[16]+(zB^2-1)*cB[13]*cB[16]+zB^2*cB[14]*cB[16]+(zB^2-1)*cB[9]*cB[17]+(-zB^2+1)*cB[10]*cB[17]-zB^2*cB[13]*cB[17], cB[12]*cB[15]-cB[9]*cB[17], cB[11]*cB[15]-cB[9]*cB[16]+(zB^2-1)*cB[11]*cB[16]+(-zB^2+1)*cB[13]*cB[16]-zB^2*cB[14]*cB[16]+(-zB^2+1)*cB[9]*cB[17]+(zB^2-1)*cB[10]*cB[17]+zB^2*cB[13]*cB[17], cB[8]*cB[15]-cB[6]*cB[17], cB[7]*cB[15]-cB[6]*cB[16], cB[11]*cB[13]-cB[9]*cB[14]-cB[7]*cB[16]+cB[6]*cB[17], cB[11]*cB[12]-zB^2*cB[9]*cB[14]+(zB^2-1)*cB[12]*cB[14]+cB[13]*cB[14]+zB^2*cB[6]*cB[17]-2*cB[7]*cB[17]+(-zB^2+1)*cB[8]*cB[17], cB[10]*cB[12]-cB[9]*cB[14], cB[9]*cB[12]-zB^2*cB[9]*cB[13]+(zB^2-1)*cB[12]*cB[13]+cB[13]^2+zB^2*cB[6]*cB[16]-cB[7]*cB[16]-cB[6]*cB[17]+(-zB^2+1)*cB[7]*cB[17], cB[10]*cB[11]+(zB^2-1)*cB[11]^2+(zB^2-1)*cB[10]*cB[14]-zB^2*cB[11]*cB[14]-cB[6]*cB[16]+(-zB^2+1)*cB[7]*cB[16]+(-zB^2+1)*cB[6]*cB[17]+zB^2*cB[7]*cB[17], cB[8]*cB[11]-cB[7]*cB[12]+cB[8]*cB[13]-cB[7]*cB[14], cB[9]*cB[10]+(zB^2-1)*cB[9]*cB[11]+(zB^2-1)*cB[10]*cB[13]-zB^2*cB[9]*cB[14]-cB[6]*cB[15]+(-2*zB^2+2)*cB[6]*cB[16]+zB^2*cB[6]*cB[17], cB[8]*cB[10]-cB[6]*cB[14], cB[7]*cB[10]+(zB^2-1)*cB[7]*cB[11]+(-zB^2+1)*cB[6]*cB[12]-cB[6]*cB[13]+(-zB^2+1)*cB[7]*cB[13]+zB^2*cB[8]*cB[13]+(zB^2-1)*cB[6]*cB[14]-zB^2*cB[7]*cB[14], cB[8]*cB[9]-cB[6]*cB[12], cB[7]*cB[9]-cB[6]*cB[11]+(-zB^2+1)*cB[7]*cB[11]+(zB^2-1)*cB[6]*cB[12]+(zB^2-1)*cB[7]*cB[13]-zB^2*cB[8]*cB[13]+(-zB^2+1)*cB[6]*cB[14]+zB^2*cB[7]*cB[14], cB[17]*cB[19]^2-cB[12]*cB[19]*cB[20]-cB[14]*cB[19]*cB[20]+cB[8]*cB[20]^2, cB[12]*cB[17]*cB[19]-zB^2*cB[13]*cB[17]*cB[19]-cB[12]^2*cB[20]+zB^2*cB[12]*cB[13]*cB[20]-cB[12]*cB[14]*cB[20]+zB^2*cB[13]*cB[14]*cB[20]-zB^2*cB[7]*cB[17]*cB[20]+cB[8]*cB[17]*cB[20], cB[10]*cB[17]*cB[19]+zB^2*cB[14]*cB[17]*cB[19]-cB[10]*cB[14]*cB[20]+(-zB^2+1)*cB[11]*cB[14]*cB[20]-zB^2*cB[12]*cB[14]*cB[20]+(zB^2-1)*cB[13]*cB[14]*cB[20], cB[7]*cB[17]*cB[19]+(zB^2-1)*cB[8]*cB[17]*cB[19]+(-zB^2+1)*cB[8]*cB[12]*cB[20]-cB[8]*cB[13]*cB[20], cB[6]*cB[17]*cB[19]+zB^2*cB[8]*cB[17]*cB[19]+(-zB^2+1)*cB[7]*cB[12]*cB[20]-zB^2*cB[8]*cB[12]*cB[20]+(2*zB^2-2)*cB[8]*cB[13]*cB[20]-cB[6]*cB[14]*cB[20]+(-zB^2+1)*cB[7]*cB[14]*cB[20], cB[7]*cB[12]*cB[19]-cB[8]*cB[13]*cB[19]+cB[7]*cB[14]*cB[19]+(zB^2-1)*cB[8]*cB[14]*cB[19]-cB[7]*cB[8]*cB[20]+(-zB^2+1)*cB[8]^2*cB[20], cB[6]*cB[12]*cB[19]+(zB^2-1)*cB[8]*cB[13]*cB[19]-cB[6]*cB[8]*cB[20]+(-zB^2+1)*cB[7]*cB[8]*cB[20], cB[10]*cB[14]*cB[16]+(zB^2-1)*cB[11]*cB[14]*cB[16]+(-zB^2+1)*cB[13]*cB[14]*cB[16]-zB^2*cB[14]^2*cB[16]-cB[10]*cB[13]*cB[17]+(-zB^2+1)*cB[9]*cB[14]*cB[17]+(zB^2-1)*cB[10]*cB[14]*cB[17]+zB^2*cB[13]*cB[14]*cB[17], cB[9]*cB[14]*cB[16]+(-zB^2+1)*cB[11]*cB[14]*cB[16]+(zB^2-1)*cB[13]*cB[14]*cB[16]+zB^2*cB[14]^2*cB[16]+(zB^2-1)*cB[11]^2*cB[17]+(zB^2-1)*cB[9]*cB[14]*cB[17]-zB^2*cB[11]*cB[14]*cB[17]-zB^2*cB[13]*cB[14]*cB[17]-cB[6]*cB[16]*cB[17]+(-zB^2+1)*cB[7]*cB[16]*cB[17]+(-zB^2+1)*cB[6]*cB[17]^2+zB^2*cB[7]*cB[17]^2, cB[6]*cB[14]*cB[16]+(zB^2-1)*cB[7]*cB[11]*cB[17]+(-zB^2+1)*cB[6]*cB[12]*cB[17]-cB[6]*cB[13]*cB[17]+(-zB^2+1)*cB[7]*cB[13]*cB[17]+zB^2*cB[8]*cB[13]*cB[17]+(zB^2-1)*cB[6]*cB[14]*cB[17]-zB^2*cB[7]*cB[14]*cB[17], cB[9]*cB[13]*cB[16]+(zB^2-1)*cB[13]^2*cB[16]+zB^2*cB[11]*cB[14]*cB[16]-cB[14]^2*cB[16]-cB[6]*cB[16]^2+(-zB^2+1)*cB[7]*cB[16]^2+(zB^2-1)*cB[9]*cB[11]*cB[17]-zB^2*cB[11]^2*cB[17]+(zB^2-1)*cB[9]*cB[13]*cB[17]-zB^2*cB[13]^2*cB[17]-2*zB^2*cB[9]*cB[14]*cB[17]+cB[11]*cB[14]*cB[17]+cB[13]*cB[14]*cB[17]+(-2*zB^2+2)*cB[6]*cB[16]*cB[17]+zB^2*cB[7]*cB[16]*cB[17]+2*zB^2*cB[6]*cB[17]^2-cB[7]*cB[17]^2, cB[7]*cB[12]*cB[13]-cB[8]*cB[13]^2-cB[6]*cB[12]*cB[14]+cB[7]*cB[13]*cB[14]-cB[7]^2*cB[17]+cB[6]*cB[8]*cB[17], cB[7]*cB[12]^2-cB[8]*cB[12]*cB[13]-zB^2*cB[6]*cB[12]*cB[14]+cB[7]*cB[12]*cB[14]+(zB^2-1)*cB[8]*cB[12]*cB[14]+cB[8]*cB[13]*cB[14]+zB^2*cB[6]*cB[8]*cB[17]-2*cB[7]*cB[8]*cB[17]+(-zB^2+1)*cB[8]^2*cB[17], cB[6]*cB[12]^2-zB^2*cB[6]*cB[12]*cB[13]+(zB^2-1)*cB[8]*cB[12]*cB[13]+cB[8]*cB[13]^2+zB^2*cB[6]*cB[7]*cB[17]-cB[7]^2*cB[17]-cB[6]*cB[8]*cB[17]+(-zB^2+1)*cB[7]*cB[8]*cB[17], cB[7]^2*cB[12]-cB[6]*cB[8]*cB[12]+zB^2*cB[6]*cB[8]*cB[13]-2*cB[7]*cB[8]*cB[13]+(-zB^2+1)*cB[8]^2*cB[13]-zB^2*cB[6]*cB[7]*cB[14]+cB[7]^2*cB[14]+cB[6]*cB[8]*cB[14]+(zB^2-1)*cB[7]*cB[8]*cB[14], cB[6]*cB[8]*cB[13]*cB[19]+(zB^2-1)*cB[7]*cB[8]*cB[13]*cB[19]-cB[6]*cB[7]*cB[14]*cB[19]+(-zB^2+1)*cB[6]*cB[8]*cB[14]*cB[19]+(-zB^2+1)*cB[7]^2*cB[8]*cB[20]+(zB^2-1)*cB[6]*cB[8]^2*cB[20], cB[6]*cB[8]*cB[12]*cB[13]-zB^2*cB[6]*cB[8]*cB[13]^2+cB[7]*cB[8]*cB[13]^2+(zB^2-1)*cB[8]^2*cB[13]^2-cB[6]*cB[7]*cB[12]*cB[14]+zB^2*cB[6]*cB[7]*cB[13]*cB[14]-cB[6]*cB[8]*cB[13]*cB[14]+(-zB^2+1)*cB[7]*cB[8]*cB[13]*cB[14]-cB[7]^3*cB[17]+cB[6]*cB[7]*cB[8]*cB[17], cB[6]*cB[7]*cB[8]*cB[13]^2+(zB^2-1)*cB[7]^2*cB[8]*cB[13]^2+(zB^2-1)*cB[6]*cB[8]^2*cB[13]^2-zB^2*cB[7]*cB[8]^2*cB[13]^2-cB[6]*cB[7]^2*cB[13]*cB[14]-cB[6]^2*cB[8]*cB[13]*cB[14]+(-4*zB^2+4)*cB[6]*cB[7]*cB[8]*cB[13]*cB[14]+zB^2*cB[7]^2*cB[8]*cB[13]*cB[14]+zB^2*cB[6]*cB[8]^2*cB[13]*cB[14]+cB[6]^2*cB[7]*cB[14]^2+(zB^2-1)*cB[6]*cB[7]^2*cB[14]^2+(zB^2-1)*cB[6]^2*cB[8]*cB[14]^2-zB^2*cB[6]*cB[7]*cB[8]*cB[14]^2+(-zB^2+1)*cB[7]^4*cB[17]+(2*zB^2-2)*cB[6]*cB[7]^2*cB[8]*cB[17]+(-zB^2+1)*cB[6]^2*cB[8]^2*cB[17] ]>,
  <"st117_222_29", "CANDIDATE", [ RB | cB[20], cB[19], cB[18], cB[5], cB[4], cB[12]*cB[16]+cB[14]*cB[16]-cB[11]*cB[17]-cB[13]*cB[17], cB[8]*cB[16]-cB[7]*cB[17], cB[14]*cB[15]-cB[10]*cB[17], cB[12]*cB[15]-cB[9]*cB[17], cB[11]*cB[15]+cB[13]*cB[15]-cB[9]*cB[16]-cB[10]*cB[16], cB[8]*cB[15]-cB[6]*cB[17], cB[7]*cB[15]-cB[6]*cB[16], cB[11]*cB[13]-cB[9]*cB[14]-cB[7]*cB[16]+cB[6]*cB[17], cB[12]^2+cB[14]^2-2*cB[8]*cB[17], cB[10]*cB[12]-cB[9]*cB[14], cB[9]*cB[12]+cB[10]*cB[14]-2*cB[6]*cB[17], cB[3]*cB[12]+zB^3*cB[3]*cB[14]-cB[2]*cB[17], cB[2]*cB[12]+zB^3*cB[2]*cB[14]-2*cB[1]*cB[17], cB[8]*cB[11]-cB[7]*cB[12]+cB[8]*cB[13]-cB[7]*cB[14], cB[8]*cB[10]-cB[6]*cB[14], cB[9]^2+cB[10]^2-2*cB[6]*cB[15], cB[8]*cB[9]-cB[6]*cB[12], cB[7]*cB[9]+cB[7]*cB[10]-cB[6]*cB[11]-cB[6]*cB[13], cB[3]*cB[9]+zB^3*cB[3]*cB[10]-cB[2]*cB[15], cB[2]*cB[9]+zB^3*cB[2]*cB[10]-2*cB[1]*cB[15], cB[3]*cB[8]+zB^3*cB[2]*cB[14]-cB[1]*cB[17], cB[2]*cB[8]-cB[1]*cB[12]+zB^3*cB[1]*cB[14], cB[3]*cB[7]+((1/2)*zB^3-1/2)*cB[2]*cB[11]+((1/2)*zB^3-1/2)*cB[2]*cB[13]-zB^3*cB[1]*cB[16], cB[3]*cB[6]+zB^3*cB[2]*cB[10]-cB[1]*cB[15], cB[2]*cB[6]-cB[1]*cB[9]+zB^3*cB[1]*cB[10], cB[2]^2-2*cB[1]*cB[3], cB[14]^2*cB[16]+(1/2)*cB[11]*cB[12]*cB[17]+(1/2)*cB[12]*cB[13]*cB[17]-(1/2)*cB[11]*cB[14]*cB[17]-(1/2)*cB[13]*cB[14]*cB[17]-cB[7]*cB[17]^2, cB[10]*cB[14]*cB[16]+(1/2)*cB[9]*cB[11]*cB[17]-(1/2)*cB[10]*cB[11]*cB[17]+(1/2)*cB[9]*cB[13]*cB[17]-(1/2)*cB[10]*cB[13]*cB[17]-cB[6]*cB[16]*cB[17], cB[9]*cB[14]*cB[16]-(1/2)*cB[9]*cB[11]*cB[17]-(1/2)*cB[10]*cB[11]*cB[17]-(1/2)*cB[9]*cB[13]*cB[17]-(1/2)*cB[10]*cB[13]*cB[17]+cB[6]*cB[16]*cB[17], cB[6]*cB[14]*cB[16]-cB[7]*cB[10]*cB[17], cB[3]*cB[14]*cB[16]+(-(1/2)*zB^3-1/2)*cB[3]*cB[11]*cB[17]+(-(1/2)*zB^3-1/2)*cB[3]*cB[13]*cB[17]+((1/2)*zB^3+1/2)*cB[2]*cB[16]*cB[17], cB[2]*cB[14]*cB[16]+(-(1/2)*zB^3-1/2)*cB[2]*cB[11]*cB[17]+(-(1/2)*zB^3-1/2)*cB[2]*cB[13]*cB[17]+(zB^3+1)*cB[1]*cB[16]*cB[17], cB[1]*cB[14]*cB[16]+(-(1/2)*zB^3+1/2)*cB[2]*cB[7]*cB[17]+((1/2)*zB^3-1/2)*cB[1]*cB[11]*cB[17]+((1/2)*zB^3-1/2)*cB[1]*cB[13]*cB[17], cB[13]^2*cB[15]-cB[9]*cB[13]*cB[16]-cB[10]*cB[13]*cB[16]+cB[6]*cB[16]^2+cB[9]*cB[10]*cB[17]-cB[6]*cB[15]*cB[17], cB[7]*cB[12]*cB[13]-cB[8]*cB[13]^2-cB[6]*cB[12]*cB[14]+cB[7]*cB[13]*cB[14]-cB[7]^2*cB[17]+cB[6]*cB[8]*cB[17], cB[6]*cB[11]*cB[12]+cB[6]*cB[12]*cB[13]+2*cB[7]*cB[10]*cB[14]-cB[6]*cB[11]*cB[14]-cB[6]*cB[13]*cB[14]-2*cB[6]*cB[7]*cB[17], cB[1]*cB[11]*cB[12]+cB[1]*cB[12]*cB[13]+(zB^3-1)*cB[2]*cB[7]*cB[14]-zB^3*cB[1]*cB[11]*cB[14]-zB^3*cB[1]*cB[13]*cB[14]-2*cB[1]*cB[7]*cB[17], cB[7]*cB[10]^2+(1/2)*cB[6]*cB[9]*cB[11]-(1/2)*cB[6]*cB[10]*cB[11]+(1/2)*cB[6]*cB[9]*cB[13]-(1/2)*cB[6]*cB[10]*cB[13]-cB[6]^2*cB[16], cB[2]*cB[7]*cB[10]+(-(1/2)*zB^3-1/2)*cB[1]*cB[9]*cB[11]+((1/2)*zB^3-1/2)*cB[1]*cB[10]*cB[11]+(-(1/2)*zB^3-1/2)*cB[1]*cB[9]*cB[13]+((1/2)*zB^3-1/2)*cB[1]*cB[10]*cB[13]+(zB^3+1)*cB[1]*cB[6]*cB[16], cB[8]*cB[12]*cB[13]^2-cB[8]*cB[13]^2*cB[14]-cB[6]*cB[12]*cB[14]^2+2*cB[7]*cB[13]*cB[14]^2-cB[6]*cB[14]^3+cB[7]^2*cB[12]*cB[17]-cB[6]*cB[8]*cB[12]*cB[17]-2*cB[7]*cB[8]*cB[13]*cB[17]-cB[7]^2*cB[14]*cB[17]+3*cB[6]*cB[8]*cB[14]*cB[17], cB[6]*cB[12]*cB[13]^2+2*cB[7]*cB[10]*cB[13]*cB[14]-cB[6]*cB[13]^2*cB[14]-cB[6]*cB[9]*cB[14]^2-cB[6]*cB[10]*cB[14]^2-2*cB[7]^2*cB[10]*cB[17]+cB[6]*cB[7]*cB[11]*cB[17]-cB[6]^2*cB[12]*cB[17]-cB[6]*cB[7]*cB[13]*cB[17]+3*cB[6]^2*cB[14]*cB[17], cB[1]*cB[12]*cB[13]^2+(zB^3-1)*cB[2]*cB[7]*cB[13]*cB[14]-zB^3*cB[1]*cB[13]^2*cB[14]-zB^3*cB[1]*cB[9]*cB[14]^2-cB[1]*cB[10]*cB[14]^2+cB[2]*cB[7]^2*cB[17]-cB[1]*cB[6]*cB[12]*cB[17]-2*cB[1]*cB[7]*cB[13]*cB[17]+(zB^3+2)*cB[1]*cB[6]*cB[14]*cB[17], cB[8]^2*cB[13]^3+cB[6]*cB[8]*cB[12]*cB[13]*cB[14]-2*cB[7]*cB[8]*cB[13]^2*cB[14]-cB[6]*cB[7]*cB[12]*cB[14]^2+2*cB[7]^2*cB[13]*cB[14]^2-cB[6]*cB[7]*cB[14]^3+cB[7]^3*cB[12]*cB[17]-cB[6]*cB[7]*cB[8]*cB[12]*cB[17]-cB[7]^2*cB[8]*cB[13]*cB[17]-cB[6]*cB[8]^2*cB[13]*cB[17]-cB[7]^3*cB[14]*cB[17]+3*cB[6]*cB[7]*cB[8]*cB[14]*cB[17], cB[6]*cB[8]*cB[13]^3+2*cB[7]^2*cB[10]*cB[13]*cB[14]+cB[6]^2*cB[12]*cB[13]*cB[14]-2*cB[6]*cB[7]*cB[13]^2*cB[14]-cB[6]^2*cB[11]*cB[14]^2-cB[6]^2*cB[13]*cB[14]^2-2*cB[7]^3*cB[10]*cB[17]+cB[6]*cB[7]^2*cB[11]*cB[17]-cB[6]^2*cB[7]*cB[12]*cB[17]-cB[6]^2*cB[8]*cB[13]*cB[17]+3*cB[6]^2*cB[7]*cB[14]*cB[17], cB[1]*cB[8]*cB[13]^3+(zB^3-1)*cB[2]*cB[7]^2*cB[13]*cB[14]+cB[1]*cB[6]*cB[12]*cB[13]*cB[14]+(-zB^3-1)*cB[1]*cB[7]*cB[13]^2*cB[14]+(zB^3-1)*cB[1]*cB[7]*cB[10]*cB[14]^2-zB^3*cB[1]*cB[6]*cB[11]*cB[14]^2-zB^3*cB[1]*cB[6]*cB[13]*cB[14]^2+cB[2]*cB[7]^3*cB[17]-cB[1]*cB[6]*cB[7]*cB[12]*cB[17]-cB[1]*cB[7]^2*cB[13]*cB[17]-cB[1]*cB[6]*cB[8]*cB[13]*cB[17]+(zB^3+2)*cB[1]*cB[6]*cB[7]*cB[14]*cB[17] ]>,
  <"st117_222_3", "CANDIDATE", [ RB | cB[20], cB[19], cB[18], cB[16]-zB*cB[17], cB[15]-zB^2*cB[17], cB[13]-zB*cB[14], cB[11]-zB*cB[12], cB[10]-zB^2*cB[14], cB[9]-zB^2*cB[12], cB[7]-zB*cB[8], cB[6]-zB^2*cB[8], cB[3], cB[2], cB[1] ]>,
  <"st117_222_30", "CANDIDATE", [ RB | cB[20], cB[19], cB[18], cB[15]-zB^2*cB[17], cB[12]-cB[14], cB[11]-cB[13], cB[10]-zB^2*cB[14], cB[9]-zB^2*cB[14], cB[6]-zB^2*cB[8], cB[3], cB[2], cB[1], cB[13]*cB[14]-(1/2)*cB[8]*cB[16]-(1/2)*cB[7]*cB[17], cB[13]^2+zB^2*cB[14]^2-cB[7]*cB[16]-zB^2*cB[8]*cB[17], cB[5]*cB[13]+zB*cB[5]*cB[14]-cB[4]*cB[16]-zB*cB[4]*cB[17], cB[5]*cB[7]+zB*cB[5]*cB[8]-cB[4]*cB[13]-zB*cB[4]*cB[14], cB[14]^3+(-(1/2)*zB^2+1/2)*cB[8]*cB[13]*cB[16]+(zB^2-1)*cB[7]*cB[14]*cB[16]+(-(1/2)*zB^2+1/2)*cB[7]*cB[13]*cB[17]-cB[8]*cB[14]*cB[17], cB[5]*cB[14]^2+(-(1/2)*zB^3+(1/2)*zB)*cB[5]*cB[8]*cB[16]+(zB^3-zB)*cB[4]*cB[14]*cB[16]-(1/2)*cB[5]*cB[8]*cB[17]+(-(1/2)*zB^3+(1/2)*zB)*cB[4]*cB[13]*cB[17]-(1/2)*cB[4]*cB[14]*cB[17] ]>,
  <"st117_222_31", "CANDIDATE", [ RB | cB[18], cB[15]+zB^2*cB[17], cB[12]-cB[14], cB[11]-cB[13], cB[10]+zB^2*cB[14], cB[9]+zB^2*cB[14], cB[6]+zB^2*cB[8], cB[5], cB[4], cB[3], cB[2], cB[1], cB[16]*cB[19]+(-zB^2+1)*cB[17]*cB[19]-cB[13]*cB[20]+(zB^2-1)*cB[14]*cB[20], cB[13]*cB[19]+(-zB^2+1)*cB[14]*cB[19]-cB[7]*cB[20]+(zB^2-1)*cB[8]*cB[20], cB[13]*cB[14]-(1/2)*cB[8]*cB[16]-(1/2)*cB[7]*cB[17], cB[13]^2-zB^2*cB[14]^2-cB[7]*cB[16]+zB^2*cB[8]*cB[17], cB[14]^2*cB[19]+(1/2)*zB^2*cB[7]*cB[17]*cB[19]-(1/2)*cB[8]*cB[17]*cB[19]+(1/2)*zB^2*cB[8]*cB[13]*cB[20]-zB^2*cB[7]*cB[14]*cB[20]-(1/2)*cB[8]*cB[14]*cB[20], cB[14]^3+((1/2)*zB^2-1/2)*cB[8]*cB[13]*cB[16]+(-zB^2+1)*cB[7]*cB[14]*cB[16]+((1/2)*zB^2-1/2)*cB[7]*cB[13]*cB[17]-cB[8]*cB[14]*cB[17] ]>,
  <"st117_222_32", "CANDIDATE", [ RB | cB[20], cB[19], cB[18], cB[12]-cB[14], cB[11]-cB[13], cB[9]-cB[10], cB[5], cB[4], cB[3], cB[2], cB[1], cB[14]*cB[15]-cB[10]*cB[17], cB[8]*cB[15]-cB[6]*cB[17], cB[13]*cB[14]-(1/2)*cB[8]*cB[16]-(1/2)*cB[7]*cB[17], cB[13]^2+cB[10]*cB[14]-cB[7]*cB[16]-cB[6]*cB[17], cB[10]*cB[13]-(1/2)*cB[7]*cB[15]-(1/2)*cB[6]*cB[16], cB[8]*cB[10]-cB[6]*cB[14], cB[10]*cB[14]^2+(1/2)*cB[8]*cB[13]*cB[16]-cB[7]*cB[14]*cB[16]+(1/2)*cB[7]*cB[13]*cB[17]-cB[6]*cB[14]*cB[17], cB[10]^2*cB[14]+(1/2)*cB[7]*cB[13]*cB[15]-cB[7]*cB[10]*cB[16]+(1/2)*cB[6]*cB[13]*cB[16]-cB[6]*cB[10]*cB[17], cB[7]*cB[13]*cB[15]^2-2*cB[7]*cB[10]*cB[15]*cB[16]+cB[6]*cB[13]*cB[15]*cB[16]+2*cB[10]^3*cB[17]-2*cB[6]*cB[10]*cB[15]*cB[17], cB[6]*cB[14]^3+(1/2)*cB[8]^2*cB[13]*cB[16]-cB[7]*cB[8]*cB[14]*cB[16]+(1/2)*cB[7]*cB[8]*cB[13]*cB[17]-cB[6]*cB[8]*cB[14]*cB[17], cB[7]^2*cB[15]^3-4*cB[7]*cB[10]^2*cB[15]*cB[16]+2*cB[6]*cB[7]*cB[15]^2*cB[16]+cB[6]^2*cB[15]*cB[16]^2+4*cB[10]^4*cB[17]-4*cB[6]*cB[10]^2*cB[15]*cB[17] ]>,
  <"st117_222_4", "CANDIDATE", [ RB | cB[18], cB[16]+(zB^2-1)*cB[17], cB[15]+zB^2*cB[17], cB[12]-zB^2*cB[13], cB[11]+(zB^2-1)*cB[14], cB[10]+zB^2*cB[14], cB[9]+(zB^2-1)*cB[13], cB[7]+(zB^2-1)*cB[8], cB[6]+zB^2*cB[8], cB[5], cB[4], cB[3], cB[2], cB[1] ]> *];
// ---- stage Ug tail (2026-11-21): EXACT closure link with a basis change in the centraliser of eta, at the GENERIC
// point of the source family A.  Replaces the ub2 test (UBASIS computed at a random specialisation).
// Appended to the stage-C part of A + the target block (StratumB, OthersB, ...) of a ub2 job (make_stageUg.py).
// Setting: Ft = k(A) (generic point, exact), omega = A's twisted superpotential over Ft, etaF = its Nakayama.
// The centraliser of eta = prod over eigenvalues of GL(V_lambda); its blocks are the index sets with equal etaF.
// Unknowns: the entries of a block-diagonal C (identity off the repeated blocks; the diagonal torus fixes every
// target component, so off-block scalars are not needed) and an inverse u of det C.  With x_d = sum_k C[k,d] y_k,
// then a coordinate permutation pi and the Galois conjugation zeta -> zeta^k of the target, the conditions are
//   (a) eta on B's branch (independent of C: C commutes with eta);
//   (b) every coefficient of a word outside B's allowed words vanishes;
//   (c) every generator of the saturated closure ideal of the target component vanishes at (s, coefficients);
//   (d) u det C = 1.
// I = ideal of (b)-(d) in Ft[C entries, u].  I proper (1 notin I, Groebner basis over Ft) => I has a zero over the
// algebraic closure of Ft => the generic point of A, after a basis change C in GL_4(Ft-bar) commuting with eta, lies
// in the closure of the target component; since that closure is defined over K, A lies in the closure of
// GL_4 . (target family).  Verdict line: UGCONTAINED / UGRESULT.  UGPI (permutation as a sequence) and UGK (Galois
// exponent) restrict the search to the ub2 hit; unset = all pi in S_D and all k.
tT := Realtime();
Dd := D;
rotw := func< w | [w[D]] cat w[1..D-1] >;
if not assigned K1 then K1 := K; end if;
Ft2 := Ft; toFt2 := func< x | Ft!(K1!x) >;
// repeated-eigenvalue blocks of eta (generic)
blocks := []; used := {};
for i in [1..D] do
    if i in used then continue; end if;
    b := [ j : j in [1..D] | etaF[j] eq etaF[i] ]; used join:= Set(b);
    if #b gt 1 then Append(~blocks, b); end if;
end for;
nv := &+[ Integers() | #b^2 : b in blocks ];
printf "UGBLOCKS %o eta blocks %o (unknowns %o + det inverse)\n", label, blocks, nv;
PG := PolynomialRing(Ft2, nv + 1);
Cm := IdentityMatrix(PG, D); vi := 0;
for b in blocks do for r in b do for c in b do vi +:= 1; Cm[r, c] := PG.vi; end for; end for; end for;
detEq := PG.(nv + 1) * Determinant(Cm) - 1;
om2 := AssociativeArray();
for w in Keys(omega) do
    if omega[w] eq 0 then continue; end if;
    for u1, u2, u3, u4 in [1..D] do
        cf := Cm[u1, w[1]] * Cm[u2, w[2]] * Cm[u3, w[3]] * Cm[u4, w[4]];
        if cf ne 0 then
            uu := [u1, u2, u3, u4];
            if IsDefined(om2, uu) then om2[uu] +:= cf * PG!omega[w]; else om2[uu] := cf * PG!omega[w]; end if;
        end if;
    end for;
end for;
omt := AssociativeArray(); for w in Keys(om2) do if om2[w] ne 0 then omt[w] := om2[w]; end if; end for;
etat := etaF;
// closure of each target component (as in stageU_tail.m)
PRc := PolynomialRing(K, #PB + NCB);
function ClosureGens(GensB)
    mm := #PB;
    gs := []; dens := PRc!1;
    for g in GensB do
        cs, ms := CoefficientsAndMonomials(g);
        if mm eq 0 then
            nums := [ PRc!cs[i] : i in [1..#cs] ]; d := PRc!1;
        else
            dd := LCM([ Denominator(x) : x in cs ]);
            nums := [ Evaluate(Numerator(cs[i] * dd), [ PRc.j : j in [1..mm] ]) : i in [1..#cs] ];
            d := Evaluate(dd, [ PRc.j : j in [1..mm] ]);
        end if;
        Append(~gs, &+[ PRc | nums[i] * &*[ PRc | PRc.(mm + j)^Degree(ms[i], cB[j]) : j in [1..NCB] ] : i in [1..#cs] ]);
        dens *:= d;
    end for;
    J := ideal< PRc | gs >;
    J := Saturation(J, dens * &*[ PRc | PRc.j : j in [1..mm] ]);
    return Basis(J);
end function;
ClosB := [* ClosureGens(OthersB[bi][3]) : bi in [1..#OthersB] *];
// certificate data (review v20 section 6): source field and eta, target chart and saturated closure ideals
printf "UGSOURCE %o field %o\nUGSOURCE %o eta %o\n", label, Ft2, label, etaF;
printf "UGTARGET %o stratum %o N=%o E=%o P=%o words %o\n", label, StratumB, NB, EB, PB, WordsB;
for bi in [1..#OthersB] do
    printf "UGCLOSURE %o %o in K[s_1..s_%o, c_1..c_%o] (saturated by the denominators and the s_j): %o\n", label, OthersB[bi][1], #PB, NCB, ClosB[bi];
end for;
AllRotB := {};
for k in [1..NCB] do w := WordsB[k]; for st in [1..D] do Include(~AllRotB, w); w := rotw(w); end for; end for;
mB := #PB;
if mB gt 0 then
    QinvB := Transpose(Solution(Transpose(Matrix(Integers(), mB, D, PB)), IdentityMatrix(Integers(), mB)));
else
    QinvB := IdentityMatrix(Integers(), D);
end if;
sigmas := [ k : k in [1..Max(N,1)] | Gcd(k, Max(N,1)) eq 1 ];
if assigned UGK then sigmas := [ UGK ]; end if;
if Degree(K) eq 1 then sigHom := func< k, x | x >;
else sigHom := func< k, x | (hom< K -> K | z^k >)(x) >; end if;
function EquationsB(etap, omp, k, GensB)
    // returns "eta_off_stratum" or the list of equations (b), (c) in PG
    zk := toFt2(sigHom(k, zB));
    sp := [];
    if mB gt 0 then
        y := [ etap[i] / zk^EB[i] : i in [1..D] ];
        sp := [ &*[ Ft2 | y[i]^QinvB[i, j] : i in [1..D] ] : j in [1..mB] ];
    end if;
    if exists{ i : i in [1..D] | zk^EB[i] * &*[ Ft2 | sp[j]^PB[j][i] : j in [1..mB] ] ne etap[i] } then
        return "eta_off_stratum";
    end if;
    eqs := [ omp[w] : w in Keys(omp) | w notin AllRotB ];
    cp := [ IsDefined(omp, WordsB[j]) select omp[WordsB[j]] else PG!0 : j in [1..NCB] ];
    for g in GensB do
        cs, ms := CoefficientsAndMonomials(g);
        Append(~eqs, &+[ PG | PG!(toFt2(sigHom(k, cs[i])) * &*[ Ft2 | sp[j]^Degree(ms[i], PRc.j) : j in [1..mB] ])
                         * &*[ PG | cp[j]^Degree(ms[i], PRc.(mB + j)) : j in [1..NCB] ] : i in [1..#cs] ]);
    end for;
    return eqs;
end function;
perms := assigned UGPI select [ Sym(D)!UGPI ] else [ pi : pi in Sym(D) ];
hits := []; reasons := {};
for pi in perms do
    etap := [ Ft2!0 : i in [1..D] ];
    for i in [1..D] do etap[i^pi] := etat[i]; end for;
    omp := AssociativeArray();
    for w in Keys(omt) do omp[[ w[p]^pi : p in [1..D] ]] := omt[w]; end for;
    for k in sigmas do
        for bi in [1..#OthersB] do
            eqs := EquationsB(etap, omp, k, ClosB[bi]);
            if Type(eqs) eq MonStgElt then Include(~reasons, eqs); continue; end if;
            eqs := [ e : e in eqs | e ne 0 ] cat [ detEq ];
            t0 := Realtime();
            I := ideal< PG | eqs >;
            G := GroebnerBasis(I);
            proper := not (1 in I);
            printf "UGTEST %o %o pi=%o k=%o equations %o GB %o proper %o (%.1os)\n", label, OthersB[bi][1],
                [ i^pi : i in [1..D] ], k, #eqs, #G, proper, Realtime(t0);
            if proper then
                Include(~reasons, "CONTAINED");
                Append(~hits, OthersB[bi][1]);
                printf "UGCONTAINED %o %o %o pi=%o k=%o dim=%o\n", label, OthersB[bi][1], OthersB[bi][2], [ i^pi : i in [1..D] ], k,
                    Dimension(I);
                printf "UGGB %o %o %o\n", label, OthersB[bi][1], G;
            else
                Include(~reasons, "not_contained");
            end if;
        end for;
    end for;
end for;
printf "UGRESULT %o target_stratum %o hits %o reasons %o field %o (%.1os)\n", label, StratumB, Setseq(Set(hits)), reasons,
    Ft2, Realtime(tT);
printf "UGDONE %o\n", label;
quit;
