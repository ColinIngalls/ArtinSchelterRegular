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
Gens := [ R | c[18], c[13]+c[15], c[11]-c[12]+((z^1)-1)*c[14]+2*(z^1)*c[15]+(-(z^1)+1)*c[16], c[9], c[3], c[19]*c[21]-c[14]*c[22]+((z^1)-1)*c[15]*c[22], c[17]*c[21]-c[12]*c[22]+(z^1)*c[15]*c[22], c[15]*c[21]-(z^1)*c[16]*c[21]+(z^1)*c[10]*c[22], c[12]*c[21]+(-(z^1)+1)*c[14]*c[21]-c[8]*c[22]+((z^1)-1)*c[10]*c[22], c[17]*c[20]+(-(z^1)+1)*c[19]*c[20]+2*(z^1)*c[6]*c[22], c[15]*c[20]-c[6]*c[21]+c[5]*c[22], c[12]*c[20]+(-(z^1)+1)*c[14]*c[20]+2*(z^1)*c[5]*c[22], c[8]*c[20]+(-(z^1)+1)*c[10]*c[20]+2*(z^1)*c[5]*c[21], c[14]*c[19]+(-2*(z^1)+2)*c[15]*c[19]-c[16]*c[19]-(z^1)*c[4]*c[20], c[7]*c[19]+(-(z^1)+1)*c[19]*c[20]+2*(z^1)*c[6]*c[22], c[17]^2-(z^1)*c[19]^2, c[16]*c[17]-c[12]*c[19], c[15]*c[17]+((z^1)-1)*c[15]*c[19]+(z^1)*c[4]*c[20], c[14]*c[17]-c[12]*c[19]-c[4]*c[20], c[12]*c[17]-(z^1)*c[16]*c[19], c[10]*c[17]-c[8]*c[19], c[8]*c[17]-(z^1)*c[10]*c[19], c[7]*c[17]-(z^1)*c[19]*c[20], c[12]*c[16]-c[8]*c[19]+(1/2)*c[1]*c[20], c[7]*c[16]+(-(z^1)+1)*c[14]*c[20]+2*(z^1)*c[5]*c[22], c[15]^2+(-(z^1)+1)*c[14]*c[16]-2*(z^1)*c[15]*c[16]+((z^1)-1)*c[16]^2-(1/2)*c[1]*c[20], c[14]*c[15]+c[15]*c[16]-(z^1)*c[16]^2+(z^1)*c[10]*c[19]+(-(1/2)*(z^1)+1/2)*c[1]*c[20], c[12]*c[15]+c[14]*c[16]+(-(z^1)+1)*c[15]*c[16]-c[16]^2, c[8]*c[15]+((z^1)-1)*c[10]*c[15]+(z^1)*c[2]*c[20], c[7]*c[15]+c[14]*c[20]-c[16]*c[20]+(-(z^1)+1)*c[6]*c[21]+((z^1)-1)*c[5]*c[22], c[6]*c[15]-(z^1)*c[6]*c[16]+(z^1)*c[5]*c[19], c[14]^2+c[16]^2-2*c[10]*c[19], c[12]*c[14]+((z^1)-1)*c[14]*c[16]+2*(z^1)*c[15]*c[16]+(-(z^1)+1)*c[16]^2-c[8]*c[19]+(1/2)*c[1]*c[20], c[10]*c[14]+(-2*(z^1)+2)*c[10]*c[15]-c[10]*c[16]-(z^1)*c[2]*c[20], c[8]*c[14]-c[8]*c[16]-c[2]*c[20], c[7]*c[14]+(-(z^1)+1)*c[16]*c[20]+2*(z^1)*c[6]*c[21], c[4]*c[14]+c[4]*c[16]-c[1]*c[19], c[12]^2-(z^1)*c[16]^2, c[10]*c[12]-c[8]*c[16], c[8]*c[12]-(z^1)*c[10]*c[16], c[7]*c[12]-(z^1)*c[16]*c[20], c[6]*c[12]+(-(z^1)+1)*c[6]*c[14]-c[5]*c[17]+((z^1)-1)*c[5]*c[19], c[4]*c[12]-(z^1)*c[4]*c[15]+((z^1)-1)*c[4]*c[16]-(1/2)*c[1]*c[17]+(-(1/2)*(z^1)+1/2)*c[1]*c[19], c[7]*c[10]+(-(z^1)+1)*c[10]*c[20]+2*(z^1)*c[5]*c[21], c[6]*c[10]-c[5]*c[14]+((z^1)-1)*c[5]*c[15], c[4]*c[10]-c[2]*c[19], c[1]*c[10]-c[2]*c[14]-c[2]*c[16], c[8]^2-(z^1)*c[10]^2, c[7]*c[8]-(z^1)*c[10]*c[20], c[6]*c[8]-c[5]*c[12]+(z^1)*c[5]*c[15], c[4]*c[8]-c[2]*c[17], c[1]*c[8]-2*c[2]*c[12]+((z^1)-1)*c[2]*c[14]+2*(z^1)*c[2]*c[15]+(-(z^1)+1)*c[2]*c[16], c[7]^2-(z^1)*c[20]^2, c[4]*c[7]+2*c[15]*c[19]+(-(z^1)+1)*c[4]*c[20], c[2]*c[7]+2*c[10]*c[15]+(-(z^1)+1)*c[2]*c[20], c[1]*c[7]+2*(z^1)*c[16]^2-2*(z^1)*c[10]*c[19], c[4]*c[21]^2-c[1]*c[21]*c[22]+c[2]*c[22]^2, c[16]*c[20]*c[21]+((z^1)-1)*c[6]*c[21]^2-c[10]*c[20]*c[22]+(-(z^1)+1)*c[5]*c[21]*c[22], c[4]*c[20]*c[21]+((z^1)-1)*c[14]*c[16]*c[22]+(-(z^1)+1)*c[10]*c[19]*c[22]-(1/2)*c[1]*c[20]*c[22], c[14]*c[16]*c[21]-(1/2)*(z^1)*c[1]*c[20]*c[21]+(-(z^1)+1)*c[10]*c[15]*c[22]-c[10]*c[16]*c[22], c[8]*c[16]*c[21]+((z^1)-1)*c[10]*c[16]*c[21]+c[2]*c[20]*c[21]-c[8]*c[10]*c[22]+(-(z^1)+1)*c[10]^2*c[22], c[4]*c[16]*c[21]-(1/2)*(z^1)*c[1]*c[12]*c[22]-(1/2)*c[1]*c[14]*c[22]+((z^1)-1)*c[1]*c[15]*c[22]+(z^1)*c[2]*c[17]*c[22], c[4]*c[6]*c[21]+c[4]*c[5]*c[22]-c[1]*c[6]*c[22], c[4]*c[5]*c[21]-c[2]*c[6]*c[22], c[1]*c[5]*c[21]-c[2]*c[6]*c[21]-c[2]*c[5]*c[22], c[19]*c[20]^2+c[6]*c[7]*c[22]+((z^1)-1)*c[6]*c[20]*c[22], c[16]*c[20]^2+((z^1)-1)*c[6]*c[20]*c[21]+c[5]*c[7]*c[22], c[14]*c[20]^2+c[6]*c[7]*c[21]+((z^1)-1)*c[5]*c[20]*c[22], c[10]*c[20]^2+c[5]*c[7]*c[21]+((z^1)-1)*c[5]*c[20]*c[21], c[4]*c[20]^2+2*(z^1)*c[6]*c[14]*c[22]-2*(z^1)*c[5]*c[19]*c[22], c[2]*c[20]^2+2*(z^1)*c[5]*c[14]*c[21]-2*(z^1)*c[5]*c[10]*c[22], c[1]*c[20]^2+2*(z^1)*c[6]*c[14]*c[21]-2*(z^1)*c[5]*c[16]*c[22], c[19]^2*c[20]+c[6]*c[17]*c[22]+((z^1)-1)*c[6]*c[19]*c[22], c[16]*c[19]*c[20]+((z^1)-1)*c[6]*c[14]*c[22]+((z^1)-1)*c[6]*c[16]*c[22]+c[5]*c[17]*c[22]+(-(z^1)+1)*c[5]*c[19]*c[22], c[10]*c[19]*c[20]+c[5]*c[12]*c[22]+((z^1)-1)*c[5]*c[14]*c[22], c[16]^2*c[20]+((z^1)-1)*c[6]*c[16]*c[21]+c[5]*c[12]*c[22], c[14]*c[16]*c[20]+((z^1)-1)*c[6]*c[14]*c[21]+c[5]*c[12]*c[22]+(-(z^1)+1)*c[5]*c[14]*c[22]-2*(z^1)*c[5]*c[15]*c[22]+((z^1)-1)*c[5]*c[16]*c[22], c[10]*c[16]*c[20]+((z^1)-1)*c[5]*c[14]*c[21]+((z^1)-1)*c[5]*c[16]*c[21]+c[5]*c[8]*c[22]+(-(z^1)+1)*c[5]*c[10]*c[22], c[6]*c[16]*c[20]-c[5]*c[19]*c[20]+((z^1)-1)*c[6]^2*c[21]+(-(z^1)+1)*c[5]*c[6]*c[22], c[10]^2*c[20]+c[5]*c[8]*c[21]+((z^1)-1)*c[5]*c[10]*c[21], c[15]*c[19]^2-(z^1)*c[4]*c[6]*c[22], c[16]^2*c[19]-c[10]*c[19]^2+(1/2)*(z^1)*c[1]*c[19]*c[20]-c[1]*c[6]*c[22], c[15]*c[16]*c[19]+(-(z^1)+1)*c[4]*c[16]*c[20]+((1/2)*(z^1)-1/2)*c[1]*c[19]*c[20]-(z^1)*c[4]*c[5]*c[22], c[10]*c[15]*c[19]-(z^1)*c[2]*c[6]*c[22], c[4]*c[15]*c[19]-(z^1)*c[4]*c[16]*c[19]+(1/2)*(z^1)*c[1]*c[19]^2+(-(1/2)*(z^1)+1/2)*c[4]^2*c[20], c[16]^3-c[10]*c[16]*c[19]+(1/2)*(z^1)*c[1]*c[14]*c[20]-c[1]*c[5]*c[22], c[15]*c[16]^2+((1/2)*(z^1)-1/2)*c[1]*c[14]*c[20]+(-(1/2)*(z^1)+1/2)*c[1]*c[16]*c[20]+(1/2)*(z^1)*c[1]*c[6]*c[21]-(1/2)*(z^1)*c[1]*c[5]*c[22]-(z^1)*c[2]*c[6]*c[22], c[14]*c[16]^2-c[10]*c[16]*c[19]+(1/2)*(z^1)*c[1]*c[16]*c[20]-(z^1)*c[2]*c[19]*c[20]-c[1]*c[6]*c[21]+2*c[2]*c[6]*c[22], c[10]*c[16]^2-c[10]^2*c[19]+(1/2)*(z^1)*c[2]*c[14]*c[20]+(1/2)*(z^1)*c[2]*c[16]*c[20]-c[2]*c[6]*c[21]-c[2]*c[5]*c[22], c[8]*c[16]^2-c[8]*c[10]*c[19]+(1/2)*c[2]*c[14]*c[20]+(1/2)*c[2]*c[16]*c[20], c[4]*c[16]^2+((z^1)-1)*c[1]*c[15]*c[19]-c[2]*c[19]^2+(1/2)*(z^1)*c[1]*c[4]*c[20], c[10]*c[15]*c[16]+((1/2)*(z^1)-1/2)*c[2]*c[14]*c[20]+(-(1/2)*(z^1)+1/2)*c[2]*c[16]*c[20]-(z^1)*c[2]*c[5]*c[22], c[4]*c[15]*c[16]+(-(1/2)*(z^1)+1/2)*c[1]*c[12]*c[19]-c[1]*c[15]*c[19]+(1/2)*(z^1)*c[1]*c[16]*c[19]+((z^1)-1)*c[2]*c[17]*c[19]-(z^1)*c[2]*c[19]^2, c[6]*c[14]*c[16]+(-(z^1)+1)*c[5]*c[15]*c[19]-c[5]*c[16]*c[19]-(1/2)*(z^1)*c[1]*c[6]*c[20], c[5]*c[14]*c[16]-c[5]*c[10]*c[19]+(1/2)*(z^1)*c[1]*c[5]*c[20]-(z^1)*c[2]*c[6]*c[20], c[4]*c[6]*c[16]+(z^1)*c[4]*c[5]*c[17]-(1/2)*(z^1)*c[1]*c[6]*c[17]-(1/2)*c[1]*c[6]*c[19], c[4]*c[5]*c[16]+(1/2)*(z^1)*c[1]*c[5]*c[17]-(z^1)*c[2]*c[6]*c[17]-(1/2)*c[1]*c[5]*c[19], c[10]^2*c[15]-(z^1)*c[2]*c[5]*c[21], c[4]*c[5]*c[15]+((1/2)*(z^1)-1/2)*c[1]*c[5]*c[17]+(-(z^1)+1)*c[2]*c[6]*c[17]+(1/2)*(z^1)*c[1]*c[5]*c[19]-(z^1)*c[2]*c[6]*c[19], c[1]*c[5]*c[14]-c[2]*c[6]*c[14]+(-(z^1)+1)*c[1]*c[5]*c[15]-c[2]*c[6]*c[16], c[1]*c[5]*c[12]+(-(z^1)+1)*c[2]*c[6]*c[14]-(z^1)*c[1]*c[5]*c[15]+((z^1)-1)*c[2]*c[6]*c[16]-2*c[2]*c[5]*c[17], c[4]*c[5]^2-c[1]*c[5]*c[6]+c[2]*c[6]^2, c[10]^2*c[16]*c[21]-c[2]*c[5]*c[21]^2-c[10]^3*c[22], c[6]*c[16]*c[19]^2-c[5]*c[19]^3-c[4]*c[6]^2*c[22], c[4]*c[16]*c[19]^2-(1/2)*c[1]*c[19]^3+(1/2)*(z^1)*c[4]^2*c[19]*c[20]-c[4]^2*c[6]*c[22], c[1]*c[16]*c[19]^2-2*c[2]*c[19]^3+(z^1)*c[4]^2*c[16]*c[20]+2*c[4]^2*c[5]*c[22]-2*c[1]*c[4]*c[6]*c[22], c[1]*c[12]*c[19]^2-2*c[2]*c[17]*c[19]^2-c[4]^2*c[16]*c[20]+c[1]*c[4]*c[19]*c[20], c[4]*c[5]*c[19]^2-(1/2)*c[1]*c[6]*c[19]^2+(1/2)*(z^1)*c[4]^2*c[6]*c[20], c[1]*c[5]*c[19]^2-2*c[2]*c[6]*c[19]^2+(z^1)*c[4]^2*c[5]*c[20], c[1]*c[5]*c[15]*c[19]-(z^1)*c[1]*c[5]*c[16]*c[19]+2*(z^1)*c[2]*c[5]*c[19]^2+(-(z^1)+1)*c[1]*c[4]*c[5]*c[20]+((z^1)-1)*c[2]*c[4]*c[6]*c[20], c[1]*c[5]*c[15]*c[16]-(z^1)*c[2]*c[6]*c[16]^2-c[2]*c[5]*c[15]*c[19]+(z^1)*c[2]*c[5]*c[16]*c[19]+(-(1/2)*(z^1)+1/2)*c[1]^2*c[5]*c[20]+((z^1)-1)*c[2]*c[4]*c[5]*c[20]+((1/2)*(z^1)-1/2)*c[1]*c[2]*c[6]*c[20], c[1]*c[5]*c[6]*c[16]-c[2]*c[6]^2*c[16]+(1/2)*(z^1)*c[1]*c[5]^2*c[17]-(z^1)*c[2]*c[5]*c[6]*c[17]-(1/2)*c[1]*c[5]^2*c[19], c[1]^2*c[19]^3-4*c[2]*c[4]*c[19]^3+2*(z^1)*c[4]^3*c[16]*c[20]-(z^1)*c[1]*c[4]^2*c[19]*c[20]+4*c[4]^3*c[5]*c[22]-2*c[1]*c[4]^2*c[6]*c[22], c[1]^2*c[17]*c[19]^2-4*c[2]*c[4]*c[17]*c[19]^2-2*c[4]^3*c[16]*c[20]+c[1]*c[4]^2*c[19]*c[20], c[1]^2*c[6]*c[19]^2-4*c[2]*c[4]*c[6]*c[19]^2+2*(z^1)*c[4]^3*c[5]*c[20]-(z^1)*c[1]*c[4]^2*c[6]*c[20] ];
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
// ---- target stratum 112
StratumB := 112; NB := 2; EB := [0, 0, 1, 1]; PB := [[1, -1, 0, 0]];
NCB := 17; WordsB := [[3, 4, 3, 4],[3, 4, 4, 4],[3, 3, 4, 4],[3, 3, 3, 4],[1, 2, 1, 2],[1, 2, 4, 4],[1, 4, 2, 4],[1, 4, 4, 2],[1, 2, 3, 4],[1, 2, 4, 3],[1, 3, 2, 4],[1, 3, 4, 2],[1, 4, 2, 3],[1, 4, 3, 2],[1, 2, 3, 3],[1, 3, 2, 3],[1, 3, 3, 2]];
mB0 := #PB;
if mB0 gt 0 then FB := RationalFunctionField(K, mB0); else FB := K; end if;
sB1 := mB0 ge 1 select FB.1 else FB!1; sB2 := mB0 ge 2 select FB.2 else FB!1; sB3 := mB0 ge 3 select FB.3 else FB!1;
RB<[cB]> := PolynomialRing(FB, NCB);
zB := z^3;
OthersB := [*
  <"st112_222_1", "CANDIDATE", [ RB | cB[3], cB[5], cB[6], cB[7]*cB[16] + -1*cB[10]*cB[14] + -1*cB[11]*cB[13], cB[8], cB[9] + cB[10], cB[12] + cB[14], cB[15], cB[17] ]>,
  <"st112_222_6", "CANDIDATE", [ RB | cB[1]*cB[6] + -2*cB[2]*cB[10], cB[1]*cB[8] + -2*cB[2]*cB[14], cB[1]*cB[13] + -1*cB[2]*cB[16] + -1*cB[4]*cB[7], cB[1]*cB[15] + -2*cB[4]*cB[10], cB[1]*cB[17] + -2*cB[4]*cB[14], cB[2]*cB[6]*cB[13]^2 + -2*cB[2]*cB[7]*cB[10]*cB[13] + cB[2]*cB[8]*cB[10]^2 + -1*cB[4]*cB[6]^2*cB[8] + cB[4]*cB[6]*cB[7]^2, cB[2]*cB[7]*cB[13]*cB[14] + -1/2*cB[2]*cB[8]*cB[10]*cB[14] + -1/2*cB[2]*cB[8]*cB[13]^2 + 1/2*cB[4]*cB[6]*cB[8]^2 + -1/2*cB[4]*cB[7]^2*cB[8], cB[2]*cB[8]*cB[16] + -2*cB[2]*cB[13]*cB[14] + cB[4]*cB[7]*cB[8], cB[2]*cB[15] + -1*cB[4]*cB[6], cB[2]*cB[17] + -1*cB[4]*cB[8], cB[3], cB[5], cB[6]*cB[8]*cB[15] + -1*cB[6]*cB[13]^2 + -1*cB[7]^2*cB[15] + 2*cB[7]*cB[10]*cB[13] + -1*cB[8]*cB[10]^2, cB[6]*cB[14] + -1*cB[8]*cB[10], cB[6]*cB[16] + cB[7]*cB[15] + -2*cB[10]*cB[13], cB[6]*cB[17] + -1*cB[8]*cB[15], cB[7]*cB[14]*cB[15] + cB[8]*cB[10]*cB[16] + -2*cB[10]*cB[13]*cB[14], cB[7]*cB[16] + cB[8]*cB[15] + -1*cB[10]*cB[14] + -1*cB[13]^2, cB[7]*cB[17] + cB[8]*cB[16] + -2*cB[13]*cB[14], cB[8]*cB[10]*cB[16]^2 + -1*cB[8]*cB[14]*cB[15]^2 + -2*cB[10]*cB[13]*cB[14]*cB[16] + cB[10]*cB[14]^2*cB[15] + cB[13]^2*cB[14]*cB[15], cB[8]*cB[15]*cB[17] + -1*cB[8]*cB[16]^2 + -1*cB[13]^2*cB[17] + 2*cB[13]*cB[14]*cB[16] + -1*cB[14]^2*cB[15], cB[9] + -1*cB[10], cB[10]*cB[17] + -1*cB[14]*cB[15], cB[11] + -1*cB[13], cB[12] + -1*cB[14] ]>,
  <"st112_222_7", "CANDIDATE", [ RB | cB[1]*cB[6] + -2*cB[2]*cB[10], cB[1]*cB[7] + -1*cB[2]*cB[11] + -1*cB[2]*cB[13], cB[1]*cB[8] + -2*cB[2]*cB[14], cB[1]*cB[10]*cB[14] + -1*cB[1]*cB[11]*cB[13] + cB[4]*cB[7]*cB[11] + cB[4]*cB[7]*cB[13] + -2*cB[4]*cB[8]*cB[10], cB[1]*cB[15] + -2*cB[4]*cB[10], cB[1]*cB[16] + -1*cB[4]*cB[11] + -1*cB[4]*cB[13], cB[1]*cB[17] + -2*cB[4]*cB[14], cB[2]*cB[6]*cB[13]^2 + -2*cB[2]*cB[7]*cB[10]*cB[13] + cB[2]*cB[8]*cB[10]^2 + -1*cB[4]*cB[6]^2*cB[8] + cB[4]*cB[6]*cB[7]^2, cB[2]*cB[7]*cB[11]*cB[13] + -1/2*cB[2]*cB[8]*cB[10]*cB[11] + -1/2*cB[2]*cB[8]*cB[10]*cB[13] + cB[4]*cB[6]*cB[7]*cB[8] + -1*cB[4]*cB[7]^3, cB[2]*cB[10]*cB[14] + -1*cB[2]*cB[11]*cB[13] + -1*cB[4]*cB[6]*cB[8] + cB[4]*cB[7]^2, cB[2]*cB[15] + -1*cB[4]*cB[6], cB[2]*cB[16] + -1*cB[4]*cB[7], cB[2]*cB[17] + -1*cB[4]*cB[8], cB[3], cB[5], cB[6]*cB[8]*cB[15] + -1*cB[6]*cB[13]^2 + -1*cB[7]^2*cB[15] + 2*cB[7]*cB[10]*cB[13] + -1*cB[8]*cB[10]^2, cB[6]*cB[11] + cB[6]*cB[13] + -2*cB[7]*cB[10], cB[6]*cB[14] + -1*cB[8]*cB[10], cB[6]*cB[16] + -1*cB[7]*cB[15], cB[6]*cB[17] + -1*cB[8]*cB[15], cB[7]*cB[11]*cB[15] + cB[7]*cB[13]*cB[15] + -2*cB[8]*cB[10]*cB[15] + 2*cB[10]^2*cB[14] + -2*cB[10]*cB[11]*cB[13], cB[7]*cB[14] + -1/2*cB[8]*cB[11] + -1/2*cB[8]*cB[13], cB[7]*cB[16] + -1*cB[8]*cB[15] + cB[10]*cB[14] + -1*cB[11]*cB[13], cB[7]*cB[17] + -1*cB[8]*cB[16], cB[8]*cB[10]*cB[14]*cB[15] + -1/4*cB[8]*cB[11]^2*cB[15] + -1/2*cB[8]*cB[11]*cB[13]*cB[15] + -1/4*cB[8]*cB[13]^2*cB[15] + -1*cB[10]^2*cB[14]^2 + cB[10]*cB[11]*cB[13]*cB[14], cB[8]*cB[11]*cB[16] + cB[8]*cB[13]*cB[16] + -2*cB[8]*cB[14]*cB[15] + 2*cB[10]*cB[14]^2 + -2*cB[11]*cB[13]*cB[14], cB[8]*cB[15]*cB[17] + -1*cB[8]*cB[16]^2 + -1*cB[13]^2*cB[17] + 2*cB[13]*cB[14]*cB[16] + -1*cB[14]^2*cB[15], cB[9] + -1*cB[10], cB[10]*cB[16] + -1/2*cB[11]*cB[15] + -1/2*cB[13]*cB[15], cB[10]*cB[17] + -1*cB[14]*cB[15], cB[11]*cB[17] + cB[13]*cB[17] + -2*cB[14]*cB[16], cB[12] + -1*cB[14] ]>,
  <"st112_222_9", "CANDIDATE", [ RB | cB[1], cB[2], cB[3], cB[4], cB[5], cB[6]*cB[8]*cB[15] + -1*cB[6]*cB[13]^2 + -1*cB[7]^2*cB[15] + cB[7]*cB[9]*cB[13] + cB[7]*cB[10]*cB[13] + -1*cB[8]*cB[9]*cB[10], cB[6]*cB[11] + cB[6]*cB[13] + -1*cB[7]*cB[9] + -1*cB[7]*cB[10], cB[6]*cB[12] + -1*cB[8]*cB[9], cB[6]*cB[14] + -1*cB[8]*cB[10], cB[6]*cB[16] + -1*cB[7]*cB[15], cB[6]*cB[17] + -1*cB[8]*cB[15], cB[7]*cB[11]*cB[15] + cB[7]*cB[13]*cB[15] + -1*cB[8]*cB[9]*cB[15] + -1*cB[8]*cB[10]*cB[15] + cB[9]*cB[10]*cB[12] + -1*cB[9]*cB[11]*cB[13] + cB[10]^2*cB[12] + -1*cB[10]*cB[11]*cB[13], cB[7]*cB[12] + cB[7]*cB[14] + -1*cB[8]*cB[11] + -1*cB[8]*cB[13], cB[7]*cB[14]*cB[15] + -1*cB[8]*cB[10]*cB[16], cB[7]*cB[16] + -1*cB[8]*cB[15] + cB[10]*cB[12] + -1*cB[11]*cB[13], cB[7]*cB[17] + -1*cB[8]*cB[16], cB[8]*cB[9]*cB[12]*cB[15] + 2*cB[8]*cB[10]*cB[12]*cB[15] + cB[8]*cB[10]*cB[14]*cB[15] + -1*cB[8]*cB[11]^2*cB[15] + -2*cB[8]*cB[11]*cB[13]*cB[15] + -1*cB[8]*cB[13]^2*cB[15] + -1*cB[9]*cB[10]*cB[12]^2 + cB[9]*cB[11]*cB[12]*cB[13] + -2*cB[10]^2*cB[12]^2 + -1*cB[10]^2*cB[12]*cB[14] + 2*cB[10]*cB[11]*cB[12]*cB[13] + cB[10]*cB[11]*cB[13]*cB[14], cB[8]*cB[10]*cB[12]^2*cB[15] + 2*cB[8]*cB[10]*cB[12]*cB[14]*cB[15] + cB[8]*cB[10]*cB[14]^2*cB[15] + -1*cB[8]*cB[11]^2*cB[14]*cB[15] + -2*cB[8]*cB[11]*cB[13]*cB[14]*cB[15] + -1*cB[8]*cB[13]^2*cB[14]*cB[15] + -1*cB[10]^2*cB[12]^3 + -2*cB[10]^2*cB[12]^2*cB[14] + -1*cB[10]^2*cB[12]*cB[14]^2 + cB[10]*cB[11]*cB[12]^2*cB[13] + 2*cB[10]*cB[11]*cB[12]*cB[13]*cB[14] + cB[10]*cB[11]*cB[13]*cB[14]^2, cB[8]*cB[10]*cB[16]^2 + -1*cB[8]*cB[14]*cB[15]^2 + cB[10]*cB[12]*cB[14]*cB[15] + -1*cB[11]*cB[13]*cB[14]*cB[15], cB[8]*cB[11]*cB[16] + -1*cB[8]*cB[12]*cB[15] + cB[8]*cB[13]*cB[16] + -1*cB[8]*cB[14]*cB[15] + cB[10]*cB[12]^2 + cB[10]*cB[12]*cB[14] + -1*cB[11]*cB[12]*cB[13] + -1*cB[11]*cB[13]*cB[14], cB[8]*cB[15]*cB[17] + -1*cB[8]*cB[16]^2 + cB[12]*cB[13]*cB[16] + -1*cB[12]*cB[14]*cB[15] + -1*cB[13]^2*cB[17] + cB[13]*cB[14]*cB[16], cB[9]*cB[14] + -1*cB[10]*cB[12], cB[9]*cB[16] + cB[10]*cB[16] + -1*cB[11]*cB[15] + -1*cB[13]*cB[15], cB[9]*cB[17] + -1*cB[12]*cB[15], cB[10]*cB[12]*cB[16] + cB[10]*cB[14]*cB[16] + -1*cB[11]*cB[14]*cB[15] + -1*cB[13]*cB[14]*cB[15], cB[10]*cB[17] + -1*cB[14]*cB[15], cB[11]*cB[17] + -1*cB[12]*cB[16] + cB[13]*cB[17] + -1*cB[14]*cB[16] ]> *];
// ---- stage UgS tail (2026-11-22): the Ug closure test (stageUg_tail.m) against the TORSION-SPLIT pieces of stratum
// 112 (st112_222_8g1/8g2 = F83/F84, 10g1/10g2), which live over Q(i)(u) with eta = (u^2, u^-2, -1, -1).  The source
// (st120_222_30, generic point over Ft = Q(zeta_6)(p)) and the targets meet over L = Q(w), w = zeta_12:
// zeta_6 -> w^2 (fixed; the other embedding is covered by Galois symmetry), i -> w^3 or w^9 (both target
// conjugations), u -> each root of u^2 = eta_1 in L.  Unknowns, equations and verdict exactly as in stageUg_tail.m:
// block-diagonal C in the centraliser of eta (block {3,4}), u_det * det C = 1, all pi in S_4; equations = coefficients
// of words outside the target's allowed words + the saturated closure ideal of the target component at (u, coeffs).
// I proper (1 notin I, Groebner basis over Ft_L) => the generic point of A lies in the closure of GL_4 . (target).
tT := Realtime();
L<w> := CyclotomicField(12);
embK := hom< K -> L | w^2 >;
assert MinimalPolynomial(K.1) eq MinimalPolynomial(w^2);
KB := BaseRing(Ft);                       // K, or a relative extension K1 of K (e.g. K(sqrt z)) for some families
if KB cmpeq K then emb := embK;
else
    fL := Polynomial([ embK(cc) : cc in Eltseq(DefiningPolynomial(KB)) ]);
    rtL := Roots(fL); error if #rtL eq 0, "UgS: source field does not embed in L";
    emb := hom< KB -> L | embK, rtL[1][1] >;    // other roots: Galois-conjugate, covered by the two choices of i
    printf "UGSFIELD %o source field %o -> L, generator -> %o\n", label, KB, rtL[1][1];
end if;
FL := RationalFunctionField(L, Rank(Ft));
function PolL(f)
    cs, ms := CoefficientsAndMonomials(f);
    PR := PolynomialRing(L, Rank(Parent(f)));
    return &+[ PR | emb(cs[i]) * &*[ PR | PR.j^Degree(ms[i], j) : j in [1..Rank(PR)] ] : i in [1..#cs] ];
end function;
ToL := func< x | FL!PolL(Numerator(Ft!x)) / FL!PolL(Denominator(Ft!x)) >;
etaL := [ ToL(etaF[i]) : i in [1..D] ];
printf "UGSSOURCE %o eta over L = %o\n", label, etaL;
blocks := []; used := {};
for i in [1..D] do
    if i in used then continue; end if;
    b := [ j : j in [1..D] | etaL[j] eq etaL[i] ]; used join:= Set(b);
    if #b gt 1 then Append(~blocks, b); end if;
end for;
nv := &+[ Integers() | #b^2 : b in blocks ];
printf "UGSBLOCKS %o %o\n", label, blocks;
PG := PolynomialRing(FL, nv + 1);
Cm := IdentityMatrix(PG, D); vi := 0;
for b in blocks do for r in b do for c0 in b do vi +:= 1; Cm[r, c0] := PG.vi; end for; end for; end for;
detEq := PG.(nv + 1) * Determinant(Cm) - 1;
omt := AssociativeArray();
for wd in Keys(omega) do
    if omega[wd] eq 0 then continue; end if;
    cw := PG!ToL(omega[wd]);
    for u1, u2, u3, u4 in [1..D] do
        cf := Cm[u1, wd[1]] * Cm[u2, wd[2]] * Cm[u3, wd[3]] * Cm[u4, wd[4]];
        if cf ne 0 then
            uu := [u1, u2, u3, u4];
            if IsDefined(omt, uu) then omt[uu] +:= cf * cw; else omt[uu] := cf * cw; end if;
        end if;
    end for;
end for;
for k in Keys(omt) do if omt[k] eq 0 then Remove(~omt, k); end if; end for;
// targets
KT<zT> := CyclotomicField(4);
FT<sT> := RationalFunctionField(KT);
RT<[cT]> := PolynomialRing(FT, 17);
WordsT := [[3, 4, 3, 4],[3, 4, 4, 4],[3, 3, 4, 4],[3, 3, 3, 4],[1, 2, 1, 2],[1, 2, 4, 4],[1, 4, 2, 4],[1, 4, 4, 2],[1, 2, 3, 4],[1, 2, 4, 3],[1, 3, 2, 4],[1, 3, 4, 2],[1, 4, 2, 3],[1, 4, 3, 2],[1, 2, 3, 3],[1, 3, 2, 3],[1, 3, 3, 2]];
ET := [0, 0, 2, 2]; PT := [2, -2, 0, 0];
TargetsT := [*
  <"st112_222_8g1", [ RT |  cT[1]*cT[5] + -1/sT^2*cT[12]^2 + 1/sT^2*cT[14]^2, cT[1]*cT[8] + -1*cT[2]*cT[12] + -1*cT[2]*cT[14], cT[1]*cT[13] + -1*cT[2]*cT[16] + -1*cT[4]*cT[7], cT[1]*cT[17] + -1*cT[4]*cT[12] + -1*cT[4]*cT[14], cT[2]*cT[5] + -1/sT^2*cT[8]*cT[12] + 1/sT^2*cT[8]*cT[14], cT[2]*cT[7]*cT[12]*cT[13] + cT[2]*cT[7]*cT[13]*cT[14] + zT/sT*cT[2]*cT[8]*cT[12]*cT[14] + -1*cT[2]*cT[8]*cT[13]^2 + -1*cT[4]*cT[7]^2*cT[8] + -zT/sT*cT[4]*cT[8]^3, cT[2]*cT[8]*cT[16] + -1*cT[2]*cT[12]*cT[13] + -1*cT[2]*cT[13]*cT[14] + cT[4]*cT[7]*cT[8], cT[2]*cT[17] + -1*cT[4]*cT[8], cT[3], cT[4]*cT[5] + -1/sT^2*cT[12]*cT[17] + 1/sT^2*cT[14]*cT[17], cT[6] + zT/sT*cT[8], cT[7]*cT[16] + -zT/sT*cT[8]*cT[17] + zT/sT*cT[12]*cT[14] + -1*cT[13]^2, cT[7]*cT[17] + cT[8]*cT[16] + -1*cT[12]*cT[13] + -1*cT[13]*cT[14], cT[8]*cT[16]^2 + zT/sT*cT[8]*cT[17]^2 + -1*cT[12]*cT[13]*cT[16] + -zT/sT*cT[12]*cT[14]*cT[17] + cT[13]^2*cT[17] + -1*cT[13]*cT[14]*cT[16], cT[9] + zT/sT*cT[14], cT[10] + zT/sT*cT[12], cT[11] + -1*cT[13], cT[15] + zT/sT*cT[17] ] >,
  <"st112_222_8g2", [ RT |  cT[1]*cT[5] + -1/sT^2*cT[12]^2 + 1/sT^2*cT[14]^2, cT[1]*cT[8] + -1*cT[2]*cT[12] + -1*cT[2]*cT[14], cT[1]*cT[13] + -1*cT[2]*cT[16] + -1*cT[4]*cT[7], cT[1]*cT[17] + -1*cT[4]*cT[12] + -1*cT[4]*cT[14], cT[2]*cT[5] + -1/sT^2*cT[8]*cT[12] + 1/sT^2*cT[8]*cT[14], cT[2]*cT[7]*cT[12]*cT[13] + cT[2]*cT[7]*cT[13]*cT[14] + -zT/sT*cT[2]*cT[8]*cT[12]*cT[14] + -1*cT[2]*cT[8]*cT[13]^2 + -1*cT[4]*cT[7]^2*cT[8] + zT/sT*cT[4]*cT[8]^3, cT[2]*cT[8]*cT[16] + -1*cT[2]*cT[12]*cT[13] + -1*cT[2]*cT[13]*cT[14] + cT[4]*cT[7]*cT[8], cT[2]*cT[17] + -1*cT[4]*cT[8], cT[3], cT[4]*cT[5] + -1/sT^2*cT[12]*cT[17] + 1/sT^2*cT[14]*cT[17], cT[6] + -zT/sT*cT[8], cT[7]*cT[16] + zT/sT*cT[8]*cT[17] + -zT/sT*cT[12]*cT[14] + -1*cT[13]^2, cT[7]*cT[17] + cT[8]*cT[16] + -1*cT[12]*cT[13] + -1*cT[13]*cT[14], cT[8]*cT[16]^2 + -zT/sT*cT[8]*cT[17]^2 + -1*cT[12]*cT[13]*cT[16] + zT/sT*cT[12]*cT[14]*cT[17] + cT[13]^2*cT[17] + -1*cT[13]*cT[14]*cT[16], cT[9] + -zT/sT*cT[14], cT[10] + -zT/sT*cT[12], cT[11] + -1*cT[13], cT[15] + -zT/sT*cT[17] ] >,
  <"st112_222_10g1", [ RT |  cT[1], cT[2], cT[3], cT[4], cT[6] + zT/sT*cT[8], cT[7]*cT[12] + cT[7]*cT[14] + -1*cT[8]*cT[11] + -1*cT[8]*cT[13], cT[7]*cT[16] + zT/sT*cT[8]*cT[17] + -1*cT[11]*cT[13] + -zT/sT*cT[12]*cT[14], cT[7]*cT[17] + -1*cT[8]*cT[16], cT[8]*cT[11]*cT[16] + zT/sT*cT[8]*cT[12]*cT[17] + cT[8]*cT[13]*cT[16] + zT/sT*cT[8]*cT[14]*cT[17] + -1*cT[11]*cT[12]*cT[13] + -1*cT[11]*cT[13]*cT[14] + -zT/sT*cT[12]^2*cT[14] + -zT/sT*cT[12]*cT[14]^2, cT[8]*cT[16]^2 + zT/sT*cT[8]*cT[17]^2 + -1*cT[12]*cT[13]*cT[16] + -zT/sT*cT[12]*cT[14]*cT[17] + cT[13]^2*cT[17] + -1*cT[13]*cT[14]*cT[16], cT[9] + zT/sT*cT[12], cT[10] + zT/sT*cT[14], cT[11]*cT[17] + -1*cT[12]*cT[16] + cT[13]*cT[17] + -1*cT[14]*cT[16], cT[15] + zT/sT*cT[17] ] >,
  <"st112_222_10g2", [ RT |  cT[1], cT[2], cT[3], cT[4], cT[6] + -zT/sT*cT[8], cT[7]*cT[12] + cT[7]*cT[14] + -1*cT[8]*cT[11] + -1*cT[8]*cT[13], cT[7]*cT[16] + -zT/sT*cT[8]*cT[17] + -1*cT[11]*cT[13] + zT/sT*cT[12]*cT[14], cT[7]*cT[17] + -1*cT[8]*cT[16], cT[8]*cT[11]*cT[16] + -zT/sT*cT[8]*cT[12]*cT[17] + cT[8]*cT[13]*cT[16] + -zT/sT*cT[8]*cT[14]*cT[17] + -1*cT[11]*cT[12]*cT[13] + -1*cT[11]*cT[13]*cT[14] + zT/sT*cT[12]^2*cT[14] + zT/sT*cT[12]*cT[14]^2, cT[8]*cT[16]^2 + -zT/sT*cT[8]*cT[17]^2 + -1*cT[12]*cT[13]*cT[16] + zT/sT*cT[12]*cT[14]*cT[17] + cT[13]^2*cT[17] + -1*cT[13]*cT[14]*cT[16], cT[9] + -zT/sT*cT[12], cT[10] + -zT/sT*cT[14], cT[11]*cT[17] + -1*cT[12]*cT[16] + cT[13]*cT[17] + -1*cT[14]*cT[16], cT[15] + -zT/sT*cT[17] ] >
*];

PRc := PolynomialRing(KT, 1 + 17);
function ClosureGens(GensB)
    gs := []; dens := PRc!1;
    for g in GensB do
        cs, ms := CoefficientsAndMonomials(g);
        dd := LCM([ Denominator(x) : x in cs ]);
        nums := [ Evaluate(Numerator(cs[i] * dd), PRc.1) : i in [1..#cs] ];
        Append(~gs, &+[ PRc | nums[i] * &*[ PRc | PRc.(1 + j)^Degree(ms[i], cT[j]) : j in [1..17] ] : i in [1..#cs] ]);
        dens *:= Evaluate(dd, PRc.1);
    end for;
    J := Saturation(ideal< PRc | gs >, dens * PRc.1);
    return Basis(J);
end function;
Clos := [* ClosureGens(T[2]) : T in TargetsT *];
for bi in [1..#TargetsT] do printf "UGSCLOSURE %o %o %o\n", label, TargetsT[bi][1], Clos[bi]; end for;
rotw := func< x | [x[D]] cat x[1..D-1] >;
AllRot := {};
for wd in WordsT do x := wd; for st in [1..D] do Include(~AllRot, x); x := rotw(x); end for; end for;
hits := []; reasons := {};
for pi in Sym(D) do
    etap := [ FL!0 : i in [1..D] ];
    for i in [1..D] do etap[i^pi] := etaL[i]; end for;
    omp := AssociativeArray();
    for wd in Keys(omt) do omp[[ wd[p]^pi : p in [1..D] ]] := omt[wd]; end for;
    for ie in [3, 9] do
        iL := w^ie; conj := hom< KT -> L | iL >;
        if exists{ i : i in [1..D] | etap[i] ne FL!(iL^ET[i]) * (i le 2 select etap[i] / FL!(iL^ET[i]) else 1) } then ; end if;
        // eta on the branch: eta = (u^2, u^-2, iL^2, iL^2) for some u in L
        if not (etap[3] eq FL!(iL^2) and etap[4] eq FL!(iL^2) and etap[1] * etap[2] eq 1 and etap[1] in L) then
            Include(~reasons, "eta_off_branch"); continue;
        end if;
        rts := [ r[1] : r in Roots(PolynomialRing(L)![ -L!etap[1], 0, 1 ]) ];
        if #rts eq 0 then Include(~reasons, "no_root_u"); continue; end if;
        cp := [ IsDefined(omp, WordsT[j]) select omp[WordsT[j]] else PG!0 : j in [1..17] ];
        eqs0 := [ omp[wd] : wd in Keys(omp) | wd notin AllRot ];
        for uL in rts do
            for bi in [1..#TargetsT] do
                eqs := eqs0;
                for g in Clos[bi] do
                    cs, ms := CoefficientsAndMonomials(g);
                    Append(~eqs, &+[ PG | PG!(conj(cs[i]) * uL^Degree(ms[i], PRc.1)) * &*[ PG | cp[j]^Degree(ms[i], PRc.(1 + j)) : j in [1..17] ] : i in [1..#cs] ]);
                end for;
                eqs := [ e : e in eqs | e ne 0 ] cat [ detEq ];
                t0 := Realtime();
                I := ideal< PG | eqs >;
                G := GroebnerBasis(I);
                proper := not (1 in I);
                printf "UGSTEST %o %o pi=%o i->w^%o u=%o equations %o GB %o proper %o (%.1os)\n", label, TargetsT[bi][1],
                    [ i^pi : i in [1..D] ], ie, uL, #eqs, #G, proper, Realtime(t0);
                if proper then
                    Append(~hits, TargetsT[bi][1]); Include(~reasons, "CONTAINED");
                    printf "UGSCONTAINED %o %o pi=%o i->w^%o u=%o dim=%o\nUGSGB %o %o %o\n", label, TargetsT[bi][1], [ i^pi : i in [1..D] ], ie, uL, Dimension(I), label, TargetsT[bi][1], G;
                else Include(~reasons, "not_contained"); end if;
            end for;
        end for;
    end for;
end for;
printf "UGSRESULT %o hits %o reasons %o (%.1os)\nUGSDONE %o\n", label, Setseq(Set(hits)), reasons, Realtime(tT), label;
quit;
