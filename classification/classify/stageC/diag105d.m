load "SolvePipeline.m";
DoHilbert := true;
StratumId := 105; Combo := "2211"; CompId := 1;
N := 4; E := [1, 2, 2, 0]; P := []; NC := 16;
Words := [[4, 4, 4, 4],[3, 3, 4, 4],[2, 3, 2, 3],[2, 3, 4, 4],[2, 4, 3, 4],[2, 4, 4, 3],[2, 3, 3, 3],[2, 2, 4, 4],[2, 2, 3, 3],[2, 2, 2, 3],[1, 1, 3, 4],[1, 1, 4, 3],[1, 3, 1, 4],[1, 1, 2, 4],[1, 1, 4, 2],[1, 2, 1, 4]];
Entries := [<16,16,1,[0, 0, 0, 0]>,<12,12,2,[0, 0, 0, 0]>,<16,11,2,[0, 0, 0, 1]>,<15,15,2,[0, 0, 0, 2]>,<11,16,2,[0, 0, 1, 2]>,<7,10,3,[0, 0, 0, 0]>,<10,7,3,[0, 0, 1, 0]>,<8,12,4,[0, 0, 0, 0]>,<16,7,4,[0, 0, 0, 1]>,<15,14,4,[0, 0, 0, 2]>,<10,16,4,[0, 0, 1, 2]>,<8,15,5,[0, 0, 0, 0]>,<15,8,5,[0, 0, 0, 1]>,<12,14,5,[0, 0, 1, 1]>,<14,12,5,[0, 0, 1, 2]>,<7,16,6,[0, 0, 0, 0]>,<12,8,6,[0, 0, 1, 0]>,<16,10,6,[0, 0, 1, 1]>,<14,15,6,[0, 0, 1, 2]>,<7,11,7,[0, 0, 0, 0]>,<11,7,7,[0, 0, 1, 0]>,<11,10,7,[0, 0, 2, 0]>,<10,11,7,[0, 0, 3, 0]>,<8,8,8,[0, 0, 0, 0]>,<16,6,8,[0, 0, 0, 1]>,<14,14,8,[0, 0, 0, 2]>,<6,16,8,[0, 1, 0, 2]>,<7,7,9,[0, 0, 0, 0]>,<11,6,9,[0, 0, 1, 0]>,<10,10,9,[0, 0, 2, 0]>,<6,11,9,[0, 1, 2, 0]>,<7,6,10,[0, 0, 0, 0]>,<10,6,10,[0, 0, 1, 0]>,<6,10,10,[0, 1, 1, 0]>,<6,7,10,[0, 2, 1, 0]>,<4,3,11,[0, 0, 0, 0]>,<15,1,11,[0, 0, 0, 1]>,<9,13,11,[0, 0, 1, 1]>,<1,12,11,[1, 0, 1, 1]>,<3,4,12,[0, 0, 0, 0]>,<12,1,12,[0, 0, 1, 0]>,<13,9,12,[0, 0, 1, 1]>,<1,15,12,[1, 0, 1, 1]>,<4,9,13,[0, 0, 0, 0]>,<13,3,13,[0, 0, 0, 1]>,<3,13,13,[1, 0, 0, 1]>,<9,4,13,[1, 0, 1, 1]>,<4,2,14,[0, 0, 0, 0]>,<14,1,14,[0, 0, 0, 1]>,<5,13,14,[0, 1, 0, 1]>,<1,8,14,[1, 1, 0, 1]>,<2,4,15,[0, 0, 0, 0]>,<8,1,15,[0, 1, 0, 0]>,<13,5,15,[0, 1, 0, 1]>,<1,14,15,[1, 1, 0, 1]>,<4,5,16,[0, 0, 0, 0]>,<13,2,16,[0, 0, 0, 1]>,<2,13,16,[1, 0, 0, 1]>,<5,4,16,[1, 1, 0, 1]>];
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
Gens := [ c[1]*c[3] - c[4]^2 + c[6]^2, c[1]*c[7] - c[2]*c[4] - c[2]*c[6], c[1]*c[10] - c[4]*c[8] - c[6]*c[8], c[2]*c[3] - c[4]*c[7] + c[6]*c[7], c[2]*c[8] + c[4]*c[6] - c[5]^2, c[2]*c[10] - c[7]*c[8], c[2]*c[13]*c[16] + c[5]*c[12]^2 + c[6]*c[13]^2, c[2]*c[14] - c[5]*c[12] + c[6]*c[11], c[2]*c[15] - c[4]*c[12] + c[5]*c[11], c[2]*c[16]^2 + c[5]*c[12]*c[15] + c[6]*c[13]*c[16], c[3]*c[4]*c[6] - c[3]*c[5]^2 + c[4]*c[7]*c[8] - c[6]*c[7]*c[8], c[3]*c[4]*c[12] - c[3]*c[5]*c[11] - c[4]*c[7]*c[15] + c[6]*c[7]*c[15], c[3]*c[5]*c[12] - c[3]*c[6]*c[11] - c[5]*c[7]*c[15] + c[6]*c[7]*c[14] - c[7]*c[8]*c[11], c[3]*c[5]*c[13]^2 + c[3]*c[6]*c[11]^2 - c[6]*c[7]*c[11]*c[14] + c[6]*c[7]*c[12]*c[15] + c[7]*c[8]*c[11]^2 + c[7]*c[8]*c[12]^2, c[3]*c[8] - c[4]*c[10] + c[6]*c[10], c[3]*c[11]*c[14] - c[7]*c[14]^2 - c[10]*c[11]^2, c[3]*c[12]*c[15] - c[7]*c[15]^2 - c[10]*c[12]^2, c[3]*c[13]*c[14] - c[7]*c[14]*c[16] - c[10]*c[11]*c[13], c[3]*c[13]*c[15] - c[7]*c[15]*c[16] - c[10]*c[12]*c[13], c[3]*c[13]*c[16] - c[7]*c[16]^2 - c[10]*c[13]^2, c[4]*c[6]*c[10] - c[5]^2*c[10] + c[7]*c[8]^2, c[4]*c[6]*c[15] + c[4]*c[8]*c[12] - c[5]^2*c[15] - c[5]*c[8]*c[11], c[4]*c[10]*c[12] - c[5]*c[10]*c[11] - c[7]*c[8]*c[15], c[4]*c[10]*c[13]*c[15] - c[6]*c[10]*c[13]*c[15] - c[7]*c[8]*c[15]*c[16] - c[8]*c[10]*c[12]*c[13], c[4]*c[13]^2 + c[5]*c[11]^2 + c[5]*c[12]^2 + c[6]*c[13]^2, c[4]*c[13]*c[16] + c[5]*c[12]*c[15] - c[8]*c[13]^2, c[4]*c[14] - c[5]*c[15] - c[8]*c[11], c[4]*c[16]^2 + c[5]*c[15]^2 - c[8]*c[13]*c[16], c[5]*c[10]*c[12] - c[6]*c[10]*c[11] - c[7]*c[8]*c[14], c[5]*c[10]*c[13]^2 + c[6]*c[10]*c[11]^2 + c[7]*c[8]*c[11]*c[14], c[5]*c[10]*c[13]*c[15] - c[6]*c[10]*c[13]*c[14] - c[7]*c[8]*c[14]*c[16], c[5]*c[13]^2*c[15] + c[6]*c[12]^2*c[15] + c[8]*c[12]^3, c[5]*c[13]*c[16] + c[6]*c[12]*c[15] + c[8]*c[12]^2, c[5]*c[14] - c[6]*c[15] - c[8]*c[12], c[5]*c[16]^2 + c[6]*c[15]^2 + c[8]*c[12]*c[15], c[6]*c[10]*c[11]*c[14] - c[6]*c[10]*c[12]*c[15] + c[7]*c[8]*c[14]^2 - c[8]*c[10]*c[12]^2, c[6]*c[10]*c[12]^2*c[15] + c[6]*c[10]*c[13]^2*c[14] + c[7]*c[8]*c[13]*c[14]*c[16] + c[8]*c[10]*c[12]^3, c[6]*c[10]*c[12]*c[15]^2 + c[6]*c[10]*c[13]*c[14]*c[16] + c[7]*c[8]*c[14]*c[16]^2 + c[8]*c[10]*c[12]^2*c[15], c[6]*c[10]*c[13]*c[14]^2 - c[6]*c[10]*c[13]*c[15]^2 + c[7]*c[8]*c[14]^2*c[16] - c[8]*c[10]*c[12]*c[13]*c[15], c[6]*c[10]*c[13]*c[14]*c[16]^2 + c[6]*c[10]*c[13]*c[15]^3 + c[7]*c[8]*c[14]*c[16]^3 + c[8]*c[10]*c[12]*c[13]*c[15]^2, c[6]*c[10]*c[13]*c[15]^4 - c[6]*c[10]*c[13]*c[16]^4 - c[7]*c[8]*c[16]^5 + c[8]*c[10]*c[12]*c[13]*c[15]^3, c[9], c[11]*c[12] + c[13]^2, c[11]*c[15] + c[13]*c[16], c[11]*c[16] - c[13]*c[14], c[12]*c[14] + c[13]*c[16], c[12]*c[16] - c[13]*c[15], c[14]*c[15] + c[16]^2 ];
// Stage C: one fibre component.  Header defines StratumId, Combo, CompId, N, E,
// P, NC, Words (orbit representatives, as sequences), Entries, and after the
// rings below are built, Gens (generators of the prime Q, in c[k], s1.., z).
// Steps:
//  1. generic point of Q over a field Ft (three methods, first that works):
//       a) rational coordinate projection: Q has degree 1 over F(U);
//       b) pure binomial prime: Smith form of the exponent lattice, adjoining
//          roots (s_j = u_j^L for the stratum parameters);
//       c) toric solve + linear elimination (SolvePipeline.m).
//     CERTIFICATE: all generators vanish at the point and the Jacobian with
//     respect to the point's free parameters has the right rank.
//  2. exact rank of the relation matrix (must be 6);
//  3. Hilbert series of the generic algebra, degree 3..8 (stop at first mismatch);
//  4. for survivors: relations, and moduli = dim of the component (projective)
//     minus dim of the orbit of the centraliser of eta (Lie algebra action).
function GPD(LMs, n)
    count := 0;
    for w in CartesianPower([1..4], n) do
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

// ---------- diagnostic: redo toric solve + linear elimination, tracking dimensions
printf "dimQ (affine) = %o\n", dimQ;
status, coeffOf, liveList, freeCount, kkCur, leftovers := SolveComponentFull(GBQ, NC, F, R, label);
printf "live = %o, torus params = %o, leftovers = %o\n", liveList, freeCount, #leftovers;
for z in liveList do printf "  c%o = %o * t^%o\n", z, coeffOf[z][1], coeffOf[z][2]; end for;
m0 := freeCount;
Rt<[rr]> := PolynomialRing(kkCur, m0);
Ft0 := FieldOfFractions(Rt);
cF := AssociativeArray();
for z in liveList do cF[z] := MakeFtElt(coeffOf[z][1], coeffOf[z][2], Rt, Ft0); end for;
res := [ EvalGenAsFt(g, cF, NC, Ft0) : g in leftovers ];
pr0 := &*[ Rt.i : i in [1..m0] ];
I1 := Saturation(ideal<Rt | [ Numerator(e) : e in res | e ne 0 ]>, pr0);
printf "torus preimage of Q: dim %o, prime %o\n", Dimension(I1), IsPrime(I1);
names := [1..m0];
tv := [ Ft0.i : i in [1..m0] ]; Asave := [];
curR := Rt; curFt := Ft0; curM := m0;
for round in [1..10] do
    res := [ e : e in res | e ne 0 ];
    if #res eq 0 then printf "round %o: all residuals vanish, %o params left: t%o\n", round, curM, names; break; end if;
    nums := [ Numerator(e) : e in res ];
    fv := 0;
    back := hom< curR -> Rt | [ Rt.names[k] : k in [1..curM] ] >;
    for j in [1..#nums], i0 in [1..curM] do
        if Degree(nums[j], i0) ne 1 then continue; end if;
        A0, B0 := SplitLinear(nums[j], i0, curR, curM);
        if NormalForm(back(A0), I1) eq 0 then continue; end if;   // A vanishes on the true locus: skip
        fv := i0; fj := j; A := A0; B := B0; break;
    end for;
    if fv eq 0 then print "stuck"; break; end if;
    Ab := back(A); Bb := back(B);
    printf "round %o: eliminate t%o (original index) via A*t + B, A = %o\n   A vanishes on the true locus: %o;  B too: %o\n",
        round, names[fv], Ab, NormalForm(Ab, I1) eq 0 or Ab in Radical(I1), Bb in Radical(I1);
    keep := [ k : k in [1..curM] | k ne fv ];
    RN<[uu]> := PolynomialRing(kkCur, curM - 1);
    FN := FieldOfFractions(RN);
    AN := ReindexPolyDroppingVar(A, fv, RN, keep); BN := ReindexPolyDroppingVar(B, fv, RN, keep);
    img := [ k eq fv select FN!(-BN)/FN!AN else FN!RN.Index(keep, k) : k in [1..curM] ];
    psi := hom< curFt -> FN | img >;
    res := [ psi(res[j]) : j in [1..#res] | j ne fj ];
    tv := [ psi(x) : x in tv ]; Append(~Asave, Ab);
    names := names[keep];
    curR := RN; curFt := FN; curM := curM - 1;
end for;
FinalFt := Parent(tv[1]);
evt := func< f | Evaluate(f, tv) >;
printf "final point: I1 generators vanish: %o\n", forall{g : g in Basis(I1) | evt(g) eq 0};
printf "A of each round at the final point: %o\n", [ evt(a) eq 0 select "0" else "nonzero" : a in Asave ];
printf "residual numerators vanish at final point: %o\n", forall{e : e in [Numerator(x) : x in [ EvalGenAsFt(g, cF, NC, Ft0) : g in leftovers ]] | evt(e) eq 0};
printf "all 11 t at final point nonzero: %o\n", forall{x : x in tv | x ne 0};
printf "Jacobian rank of the final point in the %o remaining params: %o (need 6)\n", #names,
   Rank(Matrix(FinalFt, #names, m0, [ Derivative(tv[k], i) : k in [1..m0], i in [1..#names] ]));
// the true locus: which parameters are free on it?
printf "coordinate projections of the true locus to single params: free = %o\n", [ i : i in [1..m0] | IsZero(EliminationIdeal(I1, {Rt.i})) ];
quit;
