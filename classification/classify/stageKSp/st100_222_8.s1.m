load "SolvePipeline.m";
DoHilbert := false;
D := 4; NR := 16; NRel := 6;
StratumId := 100; Combo := "222"; CompId := 8;
N := 4; E := [1, 1, 2, 0]; P := []; NC := 15;
Words := [[2, 2, 3, 4],[2, 2, 4, 3],[2, 3, 2, 4],[1, 2, 3, 4],[1, 2, 4, 3],[1, 3, 2, 4],[1, 3, 4, 2],[1, 4, 2, 3],[1, 4, 3, 2],[1, 2, 2, 2],[1, 1, 3, 4],[1, 1, 4, 3],[1, 3, 1, 4],[1, 1, 2, 2],[1, 1, 1, 2]];
Entries := [<8,7,1,[0, 0, 0, 0]>,<15,6,1,[0, 0, 0, 1]>,<10,14,1,[0, 0, 1, 1]>,<6,12,1,[0, 1, 1, 1]>,<7,8,2,[0, 0, 0, 0]>,<12,6,2,[0, 0, 1, 0]>,<14,10,2,[0, 0, 1, 1]>,<6,15,2,[0, 1, 1, 1]>,<8,10,3,[0, 0, 0, 0]>,<14,7,3,[0, 0, 0, 1]>,<7,14,3,[0, 1, 0, 1]>,<10,8,3,[0, 1, 1, 1]>,<4,7,4,[0, 0, 0, 0]>,<15,2,4,[0, 0, 0, 1]>,<10,13,4,[0, 0, 1, 1]>,<5,12,4,[0, 1, 1, 1]>,<3,8,5,[0, 0, 0, 0]>,<12,2,5,[0, 0, 1, 0]>,<14,9,5,[0, 0, 1, 1]>,<5,15,5,[0, 1, 1, 1]>,<4,10,6,[0, 0, 0, 0]>,<14,3,6,[0, 0, 0, 1]>,<7,13,6,[0, 1, 0, 1]>,<9,8,6,[0, 1, 1, 1]>,<2,12,7,[0, 0, 0, 0]>,<8,3,7,[0, 1, 0, 0]>,<15,5,7,[0, 1, 0, 1]>,<9,14,7,[0, 1, 1, 1]>,<3,14,8,[0, 0, 0, 0]>,<10,4,8,[0, 0, 1, 0]>,<8,9,8,[0, 1, 1, 0]>,<13,7,8,[0, 1, 1, 1]>,<2,15,9,[0, 0, 0, 0]>,<7,4,9,[0, 1, 0, 0]>,<12,5,9,[0, 1, 1, 0]>,<13,10,9,[0, 1, 1, 1]>,<2,6,10,[0, 0, 0, 0]>,<6,2,10,[0, 1, 0, 0]>,<6,5,10,[0, 2, 0, 0]>,<5,6,10,[0, 3, 0, 0]>,<4,3,11,[0, 0, 0, 0]>,<15,1,11,[0, 0, 0, 1]>,<9,13,11,[0, 0, 1, 1]>,<1,12,11,[1, 0, 1, 1]>,<3,4,12,[0, 0, 0, 0]>,<12,1,12,[0, 0, 1, 0]>,<13,9,12,[0, 0, 1, 1]>,<1,15,12,[1, 0, 1, 1]>,<4,9,13,[0, 0, 0, 0]>,<13,3,13,[0, 0, 0, 1]>,<3,13,13,[1, 0, 0, 1]>,<9,4,13,[1, 0, 1, 1]>,<2,2,14,[0, 0, 0, 0]>,<6,1,14,[0, 1, 0, 0]>,<5,5,14,[0, 2, 0, 0]>,<1,6,14,[1, 2, 0, 0]>,<2,1,15,[0, 0, 0, 0]>,<5,1,15,[0, 1, 0, 0]>,<1,5,15,[1, 1, 0, 0]>,<1,2,15,[2, 1, 0, 0]>];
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
Gens := [ c[1]*c[5] - c[2]*c[4], c[1]*c[6] - z*c[1]*c[8] - c[3]*c[4] - z*c[3]*c[7], c[1]*c[8]^2 - 1/2*c[2]*c[4]^2 + z*c[2]*c[4]*c[7] + 1/2*c[2]*c[7]^2 - c[3]^2*c[11] - z*c[3]*c[4]*c[8] + c[3]*c[7]*c[8], c[1]*c[9] - c[2]*c[7], c[1]*c[11] - 1/2*c[4]^2 + 1/2*c[7]^2, c[1]*c[12] - 1/2*c[4]*c[5] + 1/2*c[7]*c[9], c[1]*c[13] - c[3]*c[11], c[1]*c[14] - c[4]*c[10] + c[7]*c[10], c[1]*c[15] + c[7]*c[14] - c[10]*c[11], c[2]*c[4]*c[5] - 2*z*c[2]*c[5]*c[7] - c[2]*c[7]*c[9] - 2*c[2]*c[8]^2 + 2*c[3]^2*c[12] + 2*z*c[3]*c[5]*c[8] - 2*c[3]*c[8]*c[9], c[2]*c[5]^2*c[7] - 2*z*c[2]*c[5]*c[7]*c[9] - c[2]*c[7]*c[9]^2 - 2*c[2]*c[8]^2*c[9] + 2*c[3]^2*c[9]*c[12] + 2*z*c[3]*c[5]*c[8]*c[9] - 2*c[3]*c[8]*c[9]^2, c[2]*c[6] - z*c[2]*c[8] - c[3]*c[5] - z*c[3]*c[9], c[2]*c[11] - 1/2*c[4]*c[5] + 1/2*c[7]*c[9], c[2]*c[12] - 1/2*c[5]^2 + 1/2*c[9]^2, c[2]*c[13] - c[3]*c[12], c[2]*c[14] - c[5]*c[10] + c[9]*c[10], c[2]*c[15] + c[9]*c[14] - c[10]*c[12], c[3]*c[4]*c[11] + z*c[3]*c[7]*c[11] - 1/2*c[4]^2*c[6] + 1/2*z*c[4]^2*c[8] + 1/2*c[6]*c[7]^2 - 1/2*z*c[7]^2*c[8], c[3]*c[5]*c[11] + z*c[3]*c[9]*c[11] - 1/2*c[4]*c[5]*c[6] + 1/2*z*c[4]*c[5]*c[8] + 1/2*c[6]*c[7]*c[9] - 1/2*z*c[7]*c[8]*c[9], c[3]*c[5]*c[12] + z*c[3]*c[9]*c[12] - 1/2*c[5]^2*c[6] + 1/2*z*c[5]^2*c[8] + 1/2*c[6]*c[9]^2 - 1/2*z*c[8]*c[9]^2, c[3]*c[6]*c[11] - z*c[3]*c[8]*c[11] + 1/2*c[4]^2*c[5] - 1/2*z*c[4]*c[5]*c[7] + z*c[4]*c[6]*c[8] + 1/2*c[5]*c[7]^2 - c[6]*c[7]*c[8] - 1/2*z*c[7]^2*c[9], c[3]*c[6]*c[12] - z*c[3]*c[8]*c[12] + 1/2*c[4]*c[5]^2 - 1/2*z*c[5]^2*c[7] + z*c[5]*c[6]*c[8] + 1/2*c[5]*c[7]*c[9] - c[6]*c[8]*c[9] - 1/2*z*c[7]*c[9]^2, c[3]*c[7]*c[14] + (-z - 1)*c[3]*c[10]*c[11] + 1/2*(z + 1)*c[4]*c[6]*c[10] + 1/2*(-z + 1)*c[4]*c[8]*c[10] + 1/2*(-z - 1)*c[6]*c[7]*c[10] + 1/2*(z - 1)*c[7]*c[8]*c[10], c[3]*c[9]*c[14] + (-z - 1)*c[3]*c[10]*c[12] + 1/2*(z + 1)*c[5]*c[6]*c[10] + 1/2*(-z + 1)*c[5]*c[8]*c[10] + 1/2*(-z - 1)*c[6]*c[9]*c[10] + 1/2*(z - 1)*c[8]*c[9]*c[10], c[3]*c[11]^2 - 1/2*c[4]*c[6]*c[11] + 1/2*z*c[4]*c[8]*c[11] + 1/2*z*c[6]*c[7]*c[11] + c[7]^2*c[13] + 1/2*c[7]*c[8]*c[11], c[3]*c[11]*c[12] - 1/2*c[5]*c[6]*c[11] + 1/2*z*c[5]*c[8]*c[11] + 1/2*z*c[6]*c[9]*c[11] + c[7]*c[9]*c[13] + 1/2*c[8]*c[9]*c[11], c[3]*c[11]*c[14] - c[6]*c[10]*c[11] + (z + 1)*c[7]*c[10]*c[13] + z*c[8]*c[10]*c[11], c[3]*c[12]^2 - 1/2*c[5]*c[6]*c[12] + 1/2*z*c[5]*c[8]*c[12] + 1/2*z*c[6]*c[9]*c[12] + 1/2*c[8]*c[9]*c[12] + c[9]^2*c[13], c[3]*c[12]*c[14] - c[6]*c[10]*c[12] + z*c[8]*c[10]*c[12] + (z + 1)*c[9]*c[10]*c[13], c[3]*c[13] + 1/2*c[4]*c[5] - z*c[5]*c[7] + z*c[6]*c[8] - 1/2*c[7]*c[9], c[3]*c[14]^2 + (-z - 1)*c[6]*c[10]*c[14] + (z - 1)*c[8]*c[10]*c[14] + 2*z*c[10]^2*c[13], c[3]*c[15] + 1/2*(-z - 1)*c[6]*c[14] + 1/2*(z - 1)*c[8]*c[14] + z*c[10]*c[13], c[4]^3*c[5] + c[4]^2*c[6]^2 - c[4]^2*c[8]^2 + 2*c[4]*c[5]*c[7]^2 - 4*c[4]*c[6]*c[7]*c[8] - c[6]^2*c[7]^2 + c[7]^3*c[9] + c[7]^2*c[8]^2, c[4]^2*c[5]^2 + c[4]*c[5]*c[6]^2 - c[4]*c[5]*c[8]^2 + 2*c[5]^2*c[7]^2 - 4*c[5]*c[6]*c[7]*c[8] - c[6]^2*c[7]*c[9] + c[7]^2*c[9]^2 + c[7]*c[8]^2*c[9], c[4]^2*c[5]*c[11] - z*c[4]*c[5]*c[7]*c[11] + c[4]*c[6]^2*c[11] - c[4]*c[8]^2*c[11] + c[5]*c[7]^2*c[11] - z*c[6]^2*c[7]*c[11] - 2*c[6]*c[7]^2*c[13] - 4*c[6]*c[7]*c[8]*c[11] + 2*z*c[7]^2*c[8]*c[13] - z*c[7]^2*c[9]*c[11] + z*c[7]*c[8]^2*c[11], c[4]*c[5]^3 + c[5]^2*c[6]^2 + 2*c[5]^2*c[7]*c[9] - c[5]^2*c[8]^2 - 4*c[5]*c[6]*c[8]*c[9] - c[6]^2*c[9]^2 + c[7]*c[9]^3 + c[8]^2*c[9]^2, c[4]*c[5]^2*c[11] - z*c[5]^2*c[7]*c[11] + c[5]*c[6]^2*c[11] + c[5]*c[7]*c[9]*c[11] - c[5]*c[8]^2*c[11] - z*c[6]^2*c[9]*c[11] - 2*c[6]*c[7]*c[9]*c[13] - 4*c[6]*c[8]*c[9]*c[11] + 2*z*c[7]*c[8]*c[9]*c[13] - z*c[7]*c[9]^2*c[11] + z*c[8]^2*c[9]*c[11], c[4]*c[5]*c[10]*c[11] + (-z - 1)*c[5]*c[7]*c[10]*c[11] + c[6]^2*c[10]*c[11] + (-z - 1)*c[6]*c[7]*c[8]*c[14] + (-z - 1)*c[6]*c[7]*c[10]*c[13] + (-z - 1)*c[7]^2*c[9]*c[14] + (z - 1)*c[7]*c[8]*c[10]*c[13] + (z + 2)*c[7]*c[9]*c[10]*c[11] - c[8]^2*c[10]*c[11], c[4]*c[5]*c[11]^2 - 2*z*c[5]*c[7]*c[11]^2 + c[6]^2*c[11]^2 - 2*z*c[6]*c[7]*c[11]*c[13] - 2*c[7]^2*c[13]^2 - 2*c[7]*c[8]*c[11]*c[13] - c[7]*c[9]*c[11]^2 - c[8]^2*c[11]^2, c[4]*c[9] - c[5]*c[7], c[4]*c[12] - c[5]*c[11], c[4]*c[13] - c[6]*c[11] + z*c[7]*c[13] + z*c[8]*c[11], c[4]*c[14] + c[7]*c[14] - 2*c[10]*c[11], c[4]*c[15] + c[7]*c[15] - c[11]*c[14], c[5]^4*c[7] + c[5]^2*c[6]^2*c[9] + 2*c[5]^2*c[7]*c[9]^2 - c[5]^2*c[8]^2*c[9] - 4*c[5]*c[6]*c[8]*c[9]^2 - c[6]^2*c[9]^3 + c[7]*c[9]^4 + c[8]^2*c[9]^3, c[5]^3*c[11] - z*c[5]^2*c[9]*c[11] + c[5]*c[6]^2*c[12] - c[5]*c[8]^2*c[12] + c[5]*c[9]^2*c[11] - z*c[6]^2*c[9]*c[12] - 4*c[6]*c[8]*c[9]*c[12] - 2*c[6]*c[9]^2*c[13] + z*c[8]^2*c[9]*c[12] + 2*z*c[8]*c[9]^2*c[13] - z*c[9]^3*c[11], c[5]^2*c[10]*c[11] + (-z - 1)*c[5]*c[9]*c[10]*c[11] + c[6]^2*c[10]*c[12] + (-z - 1)*c[6]*c[8]*c[9]*c[14] + (-z - 1)*c[6]*c[9]*c[10]*c[13] + (-z - 1)*c[7]*c[9]^2*c[14] - c[8]^2*c[10]*c[12] + (z - 1)*c[8]*c[9]*c[10]*c[13] + (z + 2)*c[9]^2*c[10]*c[11], c[5]^2*c[11]^2 - 2*z*c[5]*c[9]*c[11]^2 + c[6]^2*c[11]*c[12] - 2*z*c[6]*c[9]*c[11]*c[13] - 2*c[7]*c[9]*c[13]^2 - c[8]^2*c[11]*c[12] - 2*c[8]*c[9]*c[11]*c[13] - c[9]^2*c[11]^2, c[5]^2*c[11]*c[12] - 2*z*c[5]*c[9]*c[11]*c[12] + c[6]^2*c[12]^2 - 2*z*c[6]*c[9]*c[12]*c[13] - c[8]^2*c[12]^2 - 2*c[8]*c[9]*c[12]*c[13] - c[9]^2*c[11]*c[12] - 2*c[9]^2*c[13]^2, c[5]*c[6]*c[11]^3 - z*c[5]*c[8]*c[11]^3 + c[6]^2*c[11]^2*c[13] - 2*z*c[6]*c[7]*c[11]*c[13]^2 - 3*z*c[6]*c[9]*c[11]^3 - 2*c[7]^2*c[13]^3 - 2*c[7]*c[8]*c[11]*c[13]^2 - 4*c[7]*c[9]*c[11]^2*c[13] - c[8]^2*c[11]^2*c[13] - 3*c[8]*c[9]*c[11]^3, c[5]*c[6]*c[11]^2*c[12] - z*c[5]*c[8]*c[11]^2*c[12] + c[6]^2*c[11]*c[12]*c[13] - 3*z*c[6]*c[9]*c[11]^2*c[12] - 2*z*c[6]*c[9]*c[11]*c[13]^2 - 2*c[7]*c[9]*c[13]^3 - c[8]^2*c[11]*c[12]*c[13] - 3*c[8]*c[9]*c[11]^2*c[12] - 2*c[8]*c[9]*c[11]*c[13]^2 - 4*c[9]^2*c[11]^2*c[13], c[5]*c[6]*c[11]*c[12]^2 - z*c[5]*c[8]*c[11]*c[12]^2 + c[6]^2*c[12]^2*c[13] - 3*z*c[6]*c[9]*c[11]*c[12]^2 - 2*z*c[6]*c[9]*c[12]*c[13]^2 - c[8]^2*c[12]^2*c[13] - 3*c[8]*c[9]*c[11]*c[12]^2 - 2*c[8]*c[9]*c[12]*c[13]^2 - 4*c[9]^2*c[11]*c[12]*c[13] - 2*c[9]^2*c[13]^3, c[5]*c[10]*c[11]^2 + c[6]*c[10]*c[11]*c[13] + (-z - 1)*c[7]*c[8]*c[13]*c[14] + z*c[7]*c[9]*c[11]*c[14] + (-z - 1)*c[7]*c[10]*c[13]^2 - c[8]^2*c[11]*c[14] + z*c[8]*c[10]*c[11]*c[13] + (-2*z - 1)*c[9]*c[10]*c[11]^2, c[5]*c[10]*c[11]*c[12] + c[6]*c[10]*c[12]*c[13] - c[8]^2*c[12]*c[14] + (-z - 1)*c[8]*c[9]*c[13]*c[14] + z*c[8]*c[10]*c[12]*c[13] + z*c[9]^2*c[11]*c[14] + (-2*z - 1)*c[9]*c[10]*c[11]*c[12] + (-z - 1)*c[9]*c[10]*c[13]^2, c[5]*c[13] - c[6]*c[12] + z*c[8]*c[12] + z*c[9]*c[13], c[5]*c[14] + c[9]*c[14] - 2*c[10]*c[12], c[5]*c[15] + c[9]*c[15] - c[12]*c[14], c[6]^2*c[7]*c[11]^2*c[13]^2 + c[6]^2*c[9]*c[11]^4 - 2*z*c[6]*c[7]^2*c[11]*c[13]^3 - 4*z*c[6]*c[7]*c[9]*c[11]^3*c[13] - 2*z*c[6]*c[8]*c[9]*c[11]^4 - 2*c[7]^3*c[13]^4 - 2*c[7]^2*c[8]*c[11]*c[13]^3 - 4*c[7]^2*c[9]*c[11]^2*c[13]^2 - c[7]*c[8]^2*c[11]^2*c[13]^2 - 4*c[7]*c[8]*c[9]*c[11]^3*c[13] - c[8]^2*c[9]*c[11]^4, c[6]^2*c[11]^3*c[12] + c[6]^2*c[11]^2*c[13]^2 - 2*z*c[6]*c[7]*c[11]*c[13]^3 - 2*z*c[6]*c[8]*c[11]^3*c[12] - 4*z*c[6]*c[9]*c[11]^3*c[13] - 2*c[7]^2*c[13]^4 - 2*c[7]*c[8]*c[11]*c[13]^3 - 4*c[7]*c[9]*c[11]^2*c[13]^2 - c[8]^2*c[11]^3*c[12] - c[8]^2*c[11]^2*c[13]^2 - 4*c[8]*c[9]*c[11]^3*c[13], c[6]^2*c[11]^2*c[12]^2 + c[6]^2*c[11]*c[12]*c[13]^2 - 2*z*c[6]*c[8]*c[11]^2*c[12]^2 - 4*z*c[6]*c[9]*c[11]^2*c[12]*c[13] - 2*z*c[6]*c[9]*c[11]*c[13]^3 - 2*c[7]*c[9]*c[13]^4 - c[8]^2*c[11]^2*c[12]^2 - c[8]^2*c[11]*c[12]*c[13]^2 - 4*c[8]*c[9]*c[11]^2*c[12]*c[13] - 2*c[8]*c[9]*c[11]*c[13]^3 - 4*c[9]^2*c[11]^2*c[13]^2, c[6]^2*c[11]*c[12]^3 + c[6]^2*c[12]^2*c[13]^2 - 2*z*c[6]*c[8]*c[11]*c[12]^3 - 4*z*c[6]*c[9]*c[11]*c[12]^2*c[13] - 2*z*c[6]*c[9]*c[12]*c[13]^3 - c[8]^2*c[11]*c[12]^3 - c[8]^2*c[12]^2*c[13]^2 - 4*c[8]*c[9]*c[11]*c[12]^2*c[13] - 2*c[8]*c[9]*c[12]*c[13]^3 - 4*c[9]^2*c[11]*c[12]*c[13]^2 - 2*c[9]^2*c[13]^4, c[6]*c[7]*c[10]*c[11]*c[13]^2 + c[6]*c[9]*c[10]*c[11]^3 + (-z - 1)*c[7]^2*c[8]*c[13]^2*c[14] + z*c[7]^2*c[9]*c[11]*c[13]*c[14] + (-z - 1)*c[7]^2*c[10]*c[13]^3 - c[7]*c[8]^2*c[11]*c[13]*c[14] + z*c[7]*c[8]*c[10]*c[11]*c[13]^2 + (-3*z - 1)*c[7]*c[9]*c[10]*c[11]^2*c[13] - z*c[8]*c[9]*c[10]*c[11]^3, c[6]*c[8]*c[14]^2 + (-z + 1)*c[6]*c[10]*c[13]*c[14] + c[7]*c[9]*c[14]^2 + (-z - 1)*c[8]*c[10]*c[13]*c[14] + (2*z - 2)*c[9]*c[10]*c[11]*c[14] - 2*z*c[10]^2*c[11]*c[12] - 2*c[10]^2*c[13]^2, c[6]*c[8]*c[15] + 1/2*(-z + 1)*c[6]*c[13]*c[14] + c[7]*c[9]*c[15] + 1/2*(-z - 1)*c[8]*c[13]*c[14] + (z - 1)*c[9]*c[11]*c[14] - z*c[10]*c[11]*c[12] - c[10]*c[13]^2, c[6]*c[10]*c[11]^2*c[12] + c[6]*c[10]*c[11]*c[13]^2 + (-z - 1)*c[7]*c[8]*c[13]^2*c[14] + z*c[7]*c[9]*c[11]*c[13]*c[14] + (-z - 1)*c[7]*c[10]*c[13]^3 - c[8]^2*c[11]*c[13]*c[14] - z*c[8]*c[10]*c[11]^2*c[12] + z*c[8]*c[10]*c[11]*c[13]^2 + (-3*z - 1)*c[9]*c[10]*c[11]^2*c[13], c[6]*c[10]*c[11]*c[12]^2 + c[6]*c[10]*c[12]*c[13]^2 - c[8]^2*c[12]*c[13]*c[14] + (-z - 1)*c[8]*c[9]*c[13]^2*c[14] - z*c[8]*c[10]*c[11]*c[12]^2 + z*c[8]*c[10]*c[12]*c[13]^2 + z*c[9]^2*c[11]*c[13]*c[14] + (-3*z - 1)*c[9]*c[10]*c[11]*c[12]*c[13] + (-z - 1)*c[9]*c[10]*c[13]^3, c[6]*c[11]*c[14] + (-z + 1)*c[7]*c[13]*c[14] - z*c[8]*c[11]*c[14] - 2*c[10]*c[11]*c[13], c[6]*c[11]*c[15] + (-z + 1)*c[7]*c[13]*c[15] - z*c[8]*c[11]*c[15] - c[11]*c[13]*c[14], c[6]*c[12]*c[14] - z*c[8]*c[12]*c[14] + (-z + 1)*c[9]*c[13]*c[14] - 2*c[10]*c[12]*c[13], c[6]*c[12]*c[15] - z*c[8]*c[12]*c[15] + (-z + 1)*c[9]*c[13]*c[15] - c[12]*c[13]*c[14], c[7]*c[8]*c[13]*c[14]^2 + 1/2*(-z - 1)*c[7]*c[9]*c[11]*c[14]^2 + (-z + 1)*c[7]*c[10]*c[13]^2*c[14] + 1/2*(-z + 1)*c[8]^2*c[11]*c[14]^2 + (-z - 1)*c[8]*c[10]*c[11]*c[13]*c[14] + 2*c[9]*c[10]*c[11]^2*c[14] + (z - 1)*c[10]^2*c[11]^2*c[12] + (z - 1)*c[10]^2*c[11]*c[13]^2, c[7]*c[8]*c[13]*c[15] + 1/2*(-z - 1)*c[7]*c[9]*c[11]*c[15] + 1/2*(-z + 1)*c[7]*c[13]^2*c[14] + 1/2*(-z + 1)*c[8]^2*c[11]*c[15] + 1/2*(-z - 1)*c[8]*c[11]*c[13]*c[14] + c[9]*c[11]^2*c[14] + 1/2*(z - 1)*c[10]*c[11]^2*c[12] + 1/2*(z - 1)*c[10]*c[11]*c[13]^2, c[7]*c[12] - c[9]*c[11], c[8]^2*c[12]*c[14]^2 + (z + 1)*c[8]*c[9]*c[13]*c[14]^2 - 2*z*c[8]*c[10]*c[12]*c[13]*c[14] - z*c[9]^2*c[11]*c[14]^2 + (2*z + 2)*c[9]*c[10]*c[11]*c[12]*c[14] + 2*c[9]*c[10]*c[13]^2*c[14] - 2*c[10]^2*c[11]*c[12]^2 - 2*c[10]^2*c[12]*c[13]^2, c[8]^2*c[12]*c[15] + (z + 1)*c[8]*c[9]*c[13]*c[15] - z*c[8]*c[12]*c[13]*c[14] - z*c[9]^2*c[11]*c[15] + (z + 1)*c[9]*c[11]*c[12]*c[14] + c[9]*c[13]^2*c[14] - c[10]*c[11]*c[12]^2 - c[10]*c[12]*c[13]^2, c[10]*c[15] - 1/2*c[14]^2 ];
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
// BINOMIAL: the stratum parameters are Ft variables too (s_j = u_j^L), so the
// Jacobian is taken of (s_1..s_m, c) and must have rank dim Q + m.
full := method eq "BINOMIAL" select [ sImg[j] : j in [1..m] ] cat pt else pt;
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
KSPSEED := 1;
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
