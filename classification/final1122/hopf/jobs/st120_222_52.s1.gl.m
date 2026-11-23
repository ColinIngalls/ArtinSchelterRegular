load "SolvePipeline.m";
DoHilbert := false;
D := 4; NR := 16; NRel := 6;
StratumId := 120; Combo := "222"; CompId := 52;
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
Gens := [ R | c[18], c[13]+c[15], c[11]-c[12]+(z-1)*c[14]+2*z*c[15]+(-z+1)*c[16], c[9], c[3], c[19]*c[21]-c[14]*c[22]+(z-1)*c[15]*c[22], c[17]*c[21]-c[12]*c[22]+z*c[15]*c[22], c[15]*c[21]-z*c[16]*c[21]+z*c[10]*c[22], c[12]*c[21]+(-z+1)*c[14]*c[21]-c[8]*c[22]+(z-1)*c[10]*c[22], c[17]*c[20]+(-z+1)*c[19]*c[20]+2*z*c[6]*c[22], c[15]*c[20]-c[6]*c[21]+c[5]*c[22], c[12]*c[20]+(-z+1)*c[14]*c[20]+2*z*c[5]*c[22], c[8]*c[20]+(-z+1)*c[10]*c[20]+2*z*c[5]*c[21], c[14]*c[19]+(-2*z+2)*c[15]*c[19]-c[16]*c[19]-z*c[4]*c[20], c[7]*c[19]+(-z+1)*c[19]*c[20]+2*z*c[6]*c[22], c[17]^2-z*c[19]^2, c[16]*c[17]-c[12]*c[19], c[15]*c[17]+(z-1)*c[15]*c[19]+z*c[4]*c[20], c[14]*c[17]-c[12]*c[19]-c[4]*c[20], c[12]*c[17]-z*c[16]*c[19], c[10]*c[17]-c[8]*c[19], c[8]*c[17]-z*c[10]*c[19], c[7]*c[17]-z*c[19]*c[20], c[12]*c[16]-c[8]*c[19]+(1/2)*c[1]*c[20], c[7]*c[16]+(-z+1)*c[14]*c[20]+2*z*c[5]*c[22], c[15]^2+(-z+1)*c[14]*c[16]-2*z*c[15]*c[16]+(z-1)*c[16]^2-(1/2)*c[1]*c[20], c[14]*c[15]+c[15]*c[16]-z*c[16]^2+z*c[10]*c[19]+(-(1/2)*z+1/2)*c[1]*c[20], c[12]*c[15]+c[14]*c[16]+(-z+1)*c[15]*c[16]-c[16]^2, c[8]*c[15]+(z-1)*c[10]*c[15]+z*c[2]*c[20], c[7]*c[15]+c[14]*c[20]-c[16]*c[20]+(-z+1)*c[6]*c[21]+(z-1)*c[5]*c[22], c[6]*c[15]-z*c[6]*c[16]+z*c[5]*c[19], c[14]^2+c[16]^2-2*c[10]*c[19], c[12]*c[14]+(z-1)*c[14]*c[16]+2*z*c[15]*c[16]+(-z+1)*c[16]^2-c[8]*c[19]+(1/2)*c[1]*c[20], c[10]*c[14]+(-2*z+2)*c[10]*c[15]-c[10]*c[16]-z*c[2]*c[20], c[8]*c[14]-c[8]*c[16]-c[2]*c[20], c[7]*c[14]+(-z+1)*c[16]*c[20]+2*z*c[6]*c[21], c[4]*c[14]+c[4]*c[16]-c[1]*c[19], c[12]^2-z*c[16]^2, c[10]*c[12]-c[8]*c[16], c[8]*c[12]-z*c[10]*c[16], c[7]*c[12]-z*c[16]*c[20], c[6]*c[12]+(-z+1)*c[6]*c[14]-c[5]*c[17]+(z-1)*c[5]*c[19], c[4]*c[12]-z*c[4]*c[15]+(z-1)*c[4]*c[16]-(1/2)*c[1]*c[17]+(-(1/2)*z+1/2)*c[1]*c[19], c[7]*c[10]+(-z+1)*c[10]*c[20]+2*z*c[5]*c[21], c[6]*c[10]-c[5]*c[14]+(z-1)*c[5]*c[15], c[4]*c[10]-c[2]*c[19], c[1]*c[10]-c[2]*c[14]-c[2]*c[16], c[8]^2-z*c[10]^2, c[7]*c[8]-z*c[10]*c[20], c[6]*c[8]-c[5]*c[12]+z*c[5]*c[15], c[4]*c[8]-c[2]*c[17], c[1]*c[8]-2*c[2]*c[12]+(z-1)*c[2]*c[14]+2*z*c[2]*c[15]+(-z+1)*c[2]*c[16], c[7]^2-z*c[20]^2, c[4]*c[7]+2*c[15]*c[19]+(-z+1)*c[4]*c[20], c[2]*c[7]+2*c[10]*c[15]+(-z+1)*c[2]*c[20], c[1]*c[7]+2*z*c[16]^2-2*z*c[10]*c[19], c[4]*c[21]^2-c[1]*c[21]*c[22]+c[2]*c[22]^2, c[16]*c[20]*c[21]+(z-1)*c[6]*c[21]^2-c[10]*c[20]*c[22]+(-z+1)*c[5]*c[21]*c[22], c[4]*c[20]*c[21]+(z-1)*c[14]*c[16]*c[22]+(-z+1)*c[10]*c[19]*c[22]-(1/2)*c[1]*c[20]*c[22], c[14]*c[16]*c[21]-(1/2)*z*c[1]*c[20]*c[21]+(-z+1)*c[10]*c[15]*c[22]-c[10]*c[16]*c[22], c[8]*c[16]*c[21]+(z-1)*c[10]*c[16]*c[21]+c[2]*c[20]*c[21]-c[8]*c[10]*c[22]+(-z+1)*c[10]^2*c[22], c[4]*c[16]*c[21]-(1/2)*z*c[1]*c[12]*c[22]-(1/2)*c[1]*c[14]*c[22]+(z-1)*c[1]*c[15]*c[22]+z*c[2]*c[17]*c[22], c[4]*c[6]*c[21]+c[4]*c[5]*c[22]-c[1]*c[6]*c[22], c[4]*c[5]*c[21]-c[2]*c[6]*c[22], c[1]*c[5]*c[21]-c[2]*c[6]*c[21]-c[2]*c[5]*c[22], c[19]*c[20]^2+c[6]*c[7]*c[22]+(z-1)*c[6]*c[20]*c[22], c[16]*c[20]^2+(z-1)*c[6]*c[20]*c[21]+c[5]*c[7]*c[22], c[14]*c[20]^2+c[6]*c[7]*c[21]+(z-1)*c[5]*c[20]*c[22], c[10]*c[20]^2+c[5]*c[7]*c[21]+(z-1)*c[5]*c[20]*c[21], c[4]*c[20]^2+2*z*c[6]*c[14]*c[22]-2*z*c[5]*c[19]*c[22], c[2]*c[20]^2+2*z*c[5]*c[14]*c[21]-2*z*c[5]*c[10]*c[22], c[1]*c[20]^2+2*z*c[6]*c[14]*c[21]-2*z*c[5]*c[16]*c[22], c[19]^2*c[20]+c[6]*c[17]*c[22]+(z-1)*c[6]*c[19]*c[22], c[16]*c[19]*c[20]+(z-1)*c[6]*c[14]*c[22]+(z-1)*c[6]*c[16]*c[22]+c[5]*c[17]*c[22]+(-z+1)*c[5]*c[19]*c[22], c[10]*c[19]*c[20]+c[5]*c[12]*c[22]+(z-1)*c[5]*c[14]*c[22], c[16]^2*c[20]+(z-1)*c[6]*c[16]*c[21]+c[5]*c[12]*c[22], c[14]*c[16]*c[20]+(z-1)*c[6]*c[14]*c[21]+c[5]*c[12]*c[22]+(-z+1)*c[5]*c[14]*c[22]-2*z*c[5]*c[15]*c[22]+(z-1)*c[5]*c[16]*c[22], c[10]*c[16]*c[20]+(z-1)*c[5]*c[14]*c[21]+(z-1)*c[5]*c[16]*c[21]+c[5]*c[8]*c[22]+(-z+1)*c[5]*c[10]*c[22], c[6]*c[16]*c[20]-c[5]*c[19]*c[20]+(z-1)*c[6]^2*c[21]+(-z+1)*c[5]*c[6]*c[22], c[10]^2*c[20]+c[5]*c[8]*c[21]+(z-1)*c[5]*c[10]*c[21], c[15]*c[19]^2-z*c[4]*c[6]*c[22], c[16]^2*c[19]-c[10]*c[19]^2+(1/2)*z*c[1]*c[19]*c[20]-c[1]*c[6]*c[22], c[15]*c[16]*c[19]+(-z+1)*c[4]*c[16]*c[20]+((1/2)*z-1/2)*c[1]*c[19]*c[20]-z*c[4]*c[5]*c[22], c[10]*c[15]*c[19]-z*c[2]*c[6]*c[22], c[4]*c[15]*c[19]-z*c[4]*c[16]*c[19]+(1/2)*z*c[1]*c[19]^2+(-(1/2)*z+1/2)*c[4]^2*c[20], c[16]^3-c[10]*c[16]*c[19]+(1/2)*z*c[1]*c[14]*c[20]-c[1]*c[5]*c[22], c[15]*c[16]^2+((1/2)*z-1/2)*c[1]*c[14]*c[20]+(-(1/2)*z+1/2)*c[1]*c[16]*c[20]+(1/2)*z*c[1]*c[6]*c[21]-(1/2)*z*c[1]*c[5]*c[22]-z*c[2]*c[6]*c[22], c[14]*c[16]^2-c[10]*c[16]*c[19]+(1/2)*z*c[1]*c[16]*c[20]-z*c[2]*c[19]*c[20]-c[1]*c[6]*c[21]+2*c[2]*c[6]*c[22], c[10]*c[16]^2-c[10]^2*c[19]+(1/2)*z*c[2]*c[14]*c[20]+(1/2)*z*c[2]*c[16]*c[20]-c[2]*c[6]*c[21]-c[2]*c[5]*c[22], c[8]*c[16]^2-c[8]*c[10]*c[19]+(1/2)*c[2]*c[14]*c[20]+(1/2)*c[2]*c[16]*c[20], c[4]*c[16]^2+(z-1)*c[1]*c[15]*c[19]-c[2]*c[19]^2+(1/2)*z*c[1]*c[4]*c[20], c[10]*c[15]*c[16]+((1/2)*z-1/2)*c[2]*c[14]*c[20]+(-(1/2)*z+1/2)*c[2]*c[16]*c[20]-z*c[2]*c[5]*c[22], c[4]*c[15]*c[16]+(-(1/2)*z+1/2)*c[1]*c[12]*c[19]-c[1]*c[15]*c[19]+(1/2)*z*c[1]*c[16]*c[19]+(z-1)*c[2]*c[17]*c[19]-z*c[2]*c[19]^2, c[6]*c[14]*c[16]+(-z+1)*c[5]*c[15]*c[19]-c[5]*c[16]*c[19]-(1/2)*z*c[1]*c[6]*c[20], c[5]*c[14]*c[16]-c[5]*c[10]*c[19]+(1/2)*z*c[1]*c[5]*c[20]-z*c[2]*c[6]*c[20], c[4]*c[6]*c[16]+z*c[4]*c[5]*c[17]-(1/2)*z*c[1]*c[6]*c[17]-(1/2)*c[1]*c[6]*c[19], c[4]*c[5]*c[16]+(1/2)*z*c[1]*c[5]*c[17]-z*c[2]*c[6]*c[17]-(1/2)*c[1]*c[5]*c[19], c[10]^2*c[15]-z*c[2]*c[5]*c[21], c[4]*c[5]*c[15]+((1/2)*z-1/2)*c[1]*c[5]*c[17]+(-z+1)*c[2]*c[6]*c[17]+(1/2)*z*c[1]*c[5]*c[19]-z*c[2]*c[6]*c[19], c[1]*c[5]*c[14]-c[2]*c[6]*c[14]+(-z+1)*c[1]*c[5]*c[15]-c[2]*c[6]*c[16], c[1]*c[5]*c[12]+(-z+1)*c[2]*c[6]*c[14]-z*c[1]*c[5]*c[15]+(z-1)*c[2]*c[6]*c[16]-2*c[2]*c[5]*c[17], c[4]*c[5]^2-c[1]*c[5]*c[6]+c[2]*c[6]^2, c[10]^2*c[16]*c[21]-c[2]*c[5]*c[21]^2-c[10]^3*c[22], c[6]*c[16]*c[19]^2-c[5]*c[19]^3-c[4]*c[6]^2*c[22], c[4]*c[16]*c[19]^2-(1/2)*c[1]*c[19]^3+(1/2)*z*c[4]^2*c[19]*c[20]-c[4]^2*c[6]*c[22], c[1]*c[16]*c[19]^2-2*c[2]*c[19]^3+z*c[4]^2*c[16]*c[20]+2*c[4]^2*c[5]*c[22]-2*c[1]*c[4]*c[6]*c[22], c[1]*c[12]*c[19]^2-2*c[2]*c[17]*c[19]^2-c[4]^2*c[16]*c[20]+c[1]*c[4]*c[19]*c[20], c[4]*c[5]*c[19]^2-(1/2)*c[1]*c[6]*c[19]^2+(1/2)*z*c[4]^2*c[6]*c[20], c[1]*c[5]*c[19]^2-2*c[2]*c[6]*c[19]^2+z*c[4]^2*c[5]*c[20], c[1]*c[5]*c[15]*c[19]-z*c[1]*c[5]*c[16]*c[19]+2*z*c[2]*c[5]*c[19]^2+(-z+1)*c[1]*c[4]*c[5]*c[20]+(z-1)*c[2]*c[4]*c[6]*c[20], c[1]*c[5]*c[15]*c[16]-z*c[2]*c[6]*c[16]^2-c[2]*c[5]*c[15]*c[19]+z*c[2]*c[5]*c[16]*c[19]+(-(1/2)*z+1/2)*c[1]^2*c[5]*c[20]+(z-1)*c[2]*c[4]*c[5]*c[20]+((1/2)*z-1/2)*c[1]*c[2]*c[6]*c[20], c[1]*c[5]*c[6]*c[16]-c[2]*c[6]^2*c[16]+(1/2)*z*c[1]*c[5]^2*c[17]-z*c[2]*c[5]*c[6]*c[17]-(1/2)*c[1]*c[5]^2*c[19], c[1]^2*c[19]^3-4*c[2]*c[4]*c[19]^3+2*z*c[4]^3*c[16]*c[20]-z*c[1]*c[4]^2*c[19]*c[20]+4*c[4]^3*c[5]*c[22]-2*c[1]*c[4]^2*c[6]*c[22], c[1]^2*c[17]*c[19]^2-4*c[2]*c[4]*c[17]*c[19]^2-2*c[4]^3*c[16]*c[20]+c[1]*c[4]^2*c[19]*c[20], c[1]^2*c[6]*c[19]^2-4*c[2]*c[4]*c[6]*c[19]^2+2*z*c[4]^3*c[5]*c[20]-z*c[1]*c[4]^2*c[6]*c[20] ];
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
SPSEED := 1;
// final1122 item 3: specialise the generic point (Ft = nested rational function field) at random integers
// (SPSEED) and continue every tail AT THAT EXACT POINT: Ft := number field, Mg := specialised relation matrix.
// A certificate at the point p (with H_{A_p^!} = (1+t)^4, checked by the K tail at p) makes the generic member
// Koszul (Thm 8.3.1); the Frobenius property is the generic stage-K check.
SetSeed(SPSEED);
spvals := [* *]; LL := Ft;
while Type(LL) eq FldFunRat do
    Append(~spvals, [ BaseRing(LL)!Random([1..60]) : j in [1..Rank(LL)] ]); LL := BaseRing(LL);
end while;
function SpX(x)
    lev := 1;
    while Type(Parent(x)) eq FldFunRat do
        d := Evaluate(Denominator(x), spvals[lev]); error if d eq 0, "spec hits a denominator";
        x := Evaluate(Numerator(x), spvals[lev]) / d; lev +:= 1;
    end while;
    return LL!x;
end function;
MgP := Matrix(LL, NR, D^2, [ [ SpX(Mg[i, j]) : j in [1..D^2] ] : i in [1..NR] ]);
assert Rank(MgP) eq NRel;
printf "SPECPOINT %o %o\n", label, spvals;
Ft := LL; Mg := MgP;
GLP := 10000; GLDMAX := 6; GLLOG := "../final1122/hopf/jobs/st120_222_52.s1.gl.progress";
// final1122/hopf: bi-Galois non-regularity test [HNVVW, arXiv:2507.05612, Thm 3.3.5] at an exact point.
// Needs: label, Ft, Mg (NR x 16 over Ft, rank NRel) at an exact point (spec_block.m), GLP (prime lower bound), GLDMAX.
// f := spanning vector of R(x)V(x)V cap V(x)R(x)V cap V(x)V(x)R  ( = (A^!_4)^* ).  Checks: dim 1, nondegenerate,
// d^2(kf) = R (so A = A(f,2)).  Then GL_4(e_poly, f) over GF(p) via a degree-1 prime of Ft (a SCREEN; exact rerun if 1 appears).
load "../final1122/hopf/glmef_lib.m";
Rb := EchelonForm(Mg); Rb := Matrix(Ft, [ Eltseq(Rb[i]) : i in [1..NRel] ]);
// reduction map Ft -> GF(p)
if Type(Ft) eq FldRat then
    p := NextPrime(GLP); kp := GF(p); red := func< x | kp!x >;
else
    Fa := AbsoluteField(Ft); OF := Integers(Fa); p := GLP; found := false;
    while not found do
        p := NextPrime(p);
        for P in Decomposition(OF, p) do
            if Degree(P[1]) eq 1 then PP := P[1]; found := true; break; end if;
        end for;
    end while;
    kres, mres := ResidueClassField(OF, PP); kp := GF(p); assert #kres eq p;
    red := function(x)
        x := Fa!x; d := Denominator(x); xn := OF!(d*x);
        return kp!Integers()!(mres(xn)) / kp!Integers()!(mres(OF!d));
    end function;
end if;
Rp := Matrix(kp, NRel, 16, [ red(x) : x in Eltseq(Rb) ]);
error if Rank(Rp) ne NRel, "bad reduction";
V4 := VectorSpace(kp, 256);
idx := func< w | ((w[1]-1)*4 + w[2]-1)*16 + (w[3]-1)*4 + w[4] >;
function Emb(pos)   // r in slot pos (1,2,3) of V^(x)4
    vs := [];
    for i in [1..NRel] do for k in [1..4] do for l in [1..4] do
        v := V4!0;
        for a in [1..4] do for b in [1..4] do
            c := Rp[i, (a-1)*4 + b]; if c eq 0 then continue; end if;
            w := pos eq 1 select [a,b,k,l] else (pos eq 2 select [k,a,b,l] else [k,l,a,b]);
            v[idx(w)] +:= c;
        end for; end for;
        Append(~vs, v);
    end for; end for; end for;
    return sub< V4 | vs >;
end function;
W := Emb(1) meet Emb(2) meet Emb(3);
printf "GLPOT %o p=%o dim(R V V cap V R V cap V V R)=%o\n", label, p, Dimension(W);
if Dimension(W) ne 1 then printf "GLVERDICT %o NOT_APPLICABLE dimW=%o\n", label, Dimension(W); quit; end if;
fv := Basis(W)[1];
f := AssociativeArray();
for w in CartesianPower([1..4], 4) do c := fv[idx([w[1],w[2],w[3],w[4]])]; if c ne 0 then f[[w[1],w[2],w[3],w[4]]] := c; end if; end for;
// nondegenerate: the 4 left contractions (nu (x) id^3)(f) independent
C1 := Matrix(kp, 4, 64, [ [ fv[(i-1)*64 + j] : j in [1..64] ] : i in [1..4] ]);
// d^2(kf): contractions by nu1 (x) nu2 on the left -> 16 vectors in V(x)V
C2 := Matrix(kp, 16, 16, [ [ fv[(i-1)*16 + j] : j in [1..16] ] : i in [1..16] ]);
sameR := Rank(VerticalJoin(C2, Rp)) eq NRel and Rank(C2) eq NRel;
printf "GLPOT %o nondegenerate=%o rank(d^2 f)=%o d^2f=R:%o #terms=%o\n", label, Rank(C1) eq 4, Rank(C2), sameR, #Keys(f);
if Rank(C1) ne 4 or not sameR then printf "GLVERDICT %o NOT_APPLICABLE\n", label; quit; end if;
e := SignPot(kp, 4);
v, d, n, t := HopfTest(kp, 4, 4, 4, e, f, GLDMAX);
printf "GLVERDICT %o %o field=GF(%o) degree=%o #GB=%o time=%os\n", label, v eq "VANISHES" select "GL_ZERO_NOT_REGULAR_MODP" else "NO_1_UP_TO_DEGREE", p, d, n, t;
quit;
