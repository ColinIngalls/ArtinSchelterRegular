load "SolvePipeline.m";
DoHilbert := false;
D := 4; NR := 16; NRel := 6;
StratumId := 93; Combo := "2211"; CompId := 8;
N := 6; E := [1, 4, 4, 0]; P := []; NC := 14;
Words := [[3, 3, 3, 4],[2, 3, 3, 4],[2, 3, 4, 3],[2, 4, 3, 3],[2, 2, 3, 4],[2, 2, 4, 3],[2, 3, 2, 4],[2, 2, 2, 4],[1, 1, 3, 4],[1, 1, 4, 3],[1, 3, 1, 4],[1, 1, 2, 4],[1, 1, 4, 2],[1, 2, 1, 4]];
Entries := [<12,11,1,[0, 0, 0, 0]>,<15,11,1,[0, 0, 0, 1]>,<11,15,1,[0, 0, 1, 1]>,<11,12,1,[0, 0, 2, 1]>,<8,11,2,[0, 0, 0, 0]>,<15,7,2,[0, 0, 0, 1]>,<11,14,2,[0, 0, 1, 1]>,<10,12,2,[0, 0, 2, 1]>,<7,12,3,[0, 0, 0, 0]>,<12,7,3,[0, 0, 1, 0]>,<15,10,3,[0, 0, 1, 1]>,<10,15,3,[0, 0, 2, 1]>,<7,15,4,[0, 0, 0, 0]>,<11,8,4,[0, 0, 1, 0]>,<12,10,4,[0, 0, 2, 0]>,<14,11,4,[0, 0, 2, 1]>,<8,7,5,[0, 0, 0, 0]>,<15,6,5,[0, 0, 0, 1]>,<10,14,5,[0, 0, 1, 1]>,<6,12,5,[0, 1, 1, 1]>,<7,8,6,[0, 0, 0, 0]>,<12,6,6,[0, 0, 1, 0]>,<14,10,6,[0, 0, 1, 1]>,<6,15,6,[0, 1, 1, 1]>,<8,10,7,[0, 0, 0, 0]>,<14,7,7,[0, 0, 0, 1]>,<7,14,7,[0, 1, 0, 1]>,<10,8,7,[0, 1, 1, 1]>,<8,6,8,[0, 0, 0, 0]>,<14,6,8,[0, 0, 0, 1]>,<6,14,8,[0, 1, 0, 1]>,<6,8,8,[0, 2, 0, 1]>,<4,3,9,[0, 0, 0, 0]>,<15,1,9,[0, 0, 0, 1]>,<9,13,9,[0, 0, 1, 1]>,<1,12,9,[1, 0, 1, 1]>,<3,4,10,[0, 0, 0, 0]>,<12,1,10,[0, 0, 1, 0]>,<13,9,10,[0, 0, 1, 1]>,<1,15,10,[1, 0, 1, 1]>,<4,9,11,[0, 0, 0, 0]>,<13,3,11,[0, 0, 0, 1]>,<3,13,11,[1, 0, 0, 1]>,<9,4,11,[1, 0, 1, 1]>,<4,2,12,[0, 0, 0, 0]>,<14,1,12,[0, 0, 0, 1]>,<5,13,12,[0, 1, 0, 1]>,<1,8,12,[1, 1, 0, 1]>,<2,4,13,[0, 0, 0, 0]>,<8,1,13,[0, 1, 0, 0]>,<13,5,13,[0, 1, 0, 1]>,<1,14,13,[1, 1, 0, 1]>,<4,5,14,[0, 0, 0, 0]>,<13,2,14,[0, 0, 0, 1]>,<2,13,14,[1, 0, 0, 1]>,<5,4,14,[1, 1, 0, 1]>];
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
Gens := [ R | c[1]*c[6] + (z - 1)*c[1]*c[7] + (-z + 1)*c[3]*c[4] - c[4]^2, c[1]*c[8] - c[4]*c[6], c[2] + (-z + 1)*c[4], c[3]*c[8] - z*c[4]*c[8] + z*c[6]^2 - c[6]*c[7], c[3]*c[13] + z*c[4]*c[13] - c[6]*c[10] + (z - 1)*c[7]*c[10], c[3]*c[14] + z*c[4]*c[14] - c[6]*c[11] + (z - 1)*c[7]*c[11], c[4]*c[8]*c[13] - 1/2*c[6]^2*c[13] + 1/2*(-z + 1)*c[6]*c[7]*c[13] + 1/2*(z - 1)*c[6]*c[8]*c[10] + 1/2*z*c[7]*c[8]*c[10], c[4]*c[8]*c[14] - 1/2*c[6]^2*c[14] + 1/2*(-z + 1)*c[6]*c[7]*c[14] + 1/2*(z - 1)*c[6]*c[8]*c[11] + 1/2*z*c[7]*c[8]*c[11], c[5] + z*c[6], c[9] - z*c[10], c[10]^2 - z*c[11]^2, c[10]*c[13] - z*c[11]*c[14], c[10]*c[14] - c[11]*c[13], c[12] - z*c[13], c[13]^2 - z*c[14]^2 ];
Others := [*
  <"st093_2211_1", [ c[2] + (-z + 1)*c[4], c[3] + z*c[4], c[5] - c[7], c[6] + (-z + 1)*c[7], c[9] - c[11], c[10] + (-z + 1)*c[11], c[12] - c[14], c[13] + (-z + 1)*c[14] ]>,
  <"st093_2211_11", [ c[1]^2*c[7]*c[14] + c[1]^2*c[8]*c[11] + 4*z*c[1]*c[3]*c[7]*c[11] + z*c[1]*c[4]^2*c[14] + 4*c[1]*c[4]*c[7]*c[10] + (-4*z + 4)*c[1]*c[4]*c[7]*c[11] + z*c[2]*c[3]*c[4]*c[10] + (-3*z + 3)*c[2]*c[4]^2*c[10] - z*c[3]^3*c[10] + (3*z - 3)*c[3]^2*c[4]*c[10] - 3*z*c[3]^2*c[4]*c[11] - 2*c[3]*c[4]^2*c[10] + (3*z - 3)*c[3]*c[4]^2*c[11] + 2*z*c[4]^3*c[10] + c[4]^3*c[11], c[1]^2*c[8]^2 + (-6*z + 6)*c[1]*c[4]*c[7]*c[8] - 12*z*c[1]*c[6]*c[7]^2 - 8*c[1]*c[7]^3 + (8*z - 8)*c[2]*c[4]*c[7]^2 + z*c[3]^2*c[6]^2 - 4*c[3]^2*c[6]*c[7] + (-8*z + 8)*c[3]^2*c[7]^2 + (12*z - 12)*c[3]*c[4]^2*c[8] - 4*z*c[3]*c[4]*c[5]*c[6] + (-14*z + 14)*c[3]*c[4]*c[6]^2 - 4*z*c[3]*c[4]*c[6]*c[7] + 4*c[3]*c[4]*c[7]^2 - 8*c[4]^3*c[8] - 8*z*c[4]^2*c[5]^2 + (8*z - 8)*c[4]^2*c[5]*c[6] + 20*z*c[4]^2*c[5]*c[7] + 15*c[4]^2*c[6]^2 + (-16*z + 16)*c[4]^2*c[6]*c[7] - 9*z*c[4]^2*c[7]^2, c[1]^2*c[8]*c[14] + (-z + 1)*c[1]*c[4]*c[7]*c[14] + (z - 1)*c[1]*c[4]*c[8]*c[11] - 4*z*c[1]*c[7]^2*c[10] - 8*c[1]*c[7]^2*c[11] - 4*c[2]*c[4]*c[7]*c[10] + 4*c[3]^2*c[7]*c[10] + (z - 1)*c[3]^2*c[7]*c[11] - z*c[3]*c[4]*c[6]*c[9] + 5*c[3]*c[4]*c[7]*c[11] + z*c[4]^2*c[5]*c[9] + (-4*z + 4)*c[4]^2*c[7]*c[10] - z*c[4]^2*c[7]*c[11], c[1]^2*c[14]^2 + (-2*z + 2)*c[1]*c[4]*c[11]*c[14] - 4*z*c[1]*c[7]*c[10]*c[11] + z*c[3]^2*c[10]^2 + (-2*z + 2)*c[3]*c[4]*c[10]^2 + 4*z*c[3]*c[4]*c[10]*c[11] + 3*c[4]^2*c[10]^2 - z*c[4]^2*c[11]^2, c[1]*c[2]*c[7] + (z - 1)*c[1]*c[3]*c[6] + 3*z*c[1]*c[3]*c[7] - c[1]*c[4]*c[6] + (2*z - 2)*c[1]*c[4]*c[7] + (-z + 1)*c[2]^2*c[4] + (z - 1)*c[2]*c[3]^2 + c[2]*c[3]*c[4] + z*c[2]*c[4]^2 - c[3]^3 - z*c[3]^2*c[4], c[1]*c[3]*c[8] + z*c[1]*c[4]*c[8] + 2*c[1]*c[6]*c[7] + (-2*z + 2)*c[1]*c[7]^2 - 2*z*c[2]*c[4]*c[7] + (-z + 1)*c[3]^2*c[6] + 2*z*c[3]^2*c[7] + (2*z - 2)*c[3]*c[4]*c[5] + (-z + 1)*c[3]*c[4]*c[7] - z*c[4]^2*c[6] - c[4]^2*c[7], c[1]*c[4]*c[8]^2*c[11] - z*c[1]*c[7]^3*c[14] - z*c[1]*c[7]^2*c[8]*c[11] + (-z + 1)*c[3]*c[7]^3*c[9] - c[3]*c[7]^3*c[10] + (-2*z + 2)*c[3]*c[7]^3*c[11] + 4*z*c[4]^3*c[8]*c[14] - 2*z*c[4]^2*c[6]^2*c[14] + z*c[4]^2*c[6]*c[7]*c[13] + c[4]^2*c[6]*c[7]*c[14] - 3*z*c[4]^2*c[6]*c[8]*c[10] - 7*c[4]^2*c[6]*c[8]*c[11] + (z - 1)*c[4]^2*c[7]^2*c[14] + 3*c[4]^2*c[7]*c[8]*c[10] + (-z + 1)*c[4]^2*c[7]*c[8]*c[11] + c[4]*c[5]*c[7]^2*c[9] + c[4]*c[6]^3*c[9] + 3*c[4]*c[6]^3*c[11] + (-z + 1)*c[4]*c[6]^2*c[7]*c[9] - 3*c[4]*c[6]^2*c[7]*c[10] + (z - 1)*c[4]*c[6]^2*c[7]*c[11] + z*c[4]*c[6]*c[7]^2*c[9] + (-2*z + 2)*c[4]*c[6]*c[7]^2*c[10] - z*c[4]*c[6]*c[7]^2*c[11] + c[4]*c[7]^3*c[9] - z*c[4]*c[7]^3*c[10] + 2*c[4]*c[7]^3*c[11], c[1]*c[4]*c[8]*c[14] + z*c[1]*c[7]^2*c[14] + z*c[1]*c[7]*c[8]*c[11] + (z - 1)*c[3]*c[7]^2*c[9] + c[3]*c[7]^2*c[10] + (2*z - 2)*c[3]*c[7]^2*c[11] - c[4]^2*c[8]*c[10] + (2*z - 2)*c[4]^2*c[8]*c[11] - c[4]*c[5]*c[7]*c[9] + (-z + 1)*c[4]*c[6]^2*c[11] - z*c[4]*c[6]*c[7]*c[9] + (z - 1)*c[4]*c[6]*c[7]*c[10] - c[4]*c[7]^2*c[9] + z*c[4]*c[7]^2*c[10] - 2*c[4]*c[7]^2*c[11], c[1]*c[4]*c[14]^2 - z*c[1]*c[7]*c[11]*c[14] - z*c[1]*c[8]*c[11]^2 + (-z + 1)*c[3]*c[7]*c[9]*c[11] - c[3]*c[7]*c[10]*c[11] + (-2*z + 2)*c[3]*c[7]*c[11]^2 + z*c[4]^2*c[10]*c[13] - c[4]^2*c[11]*c[13] + (-z + 1)*c[4]^2*c[11]*c[14] + z*c[4]*c[6]*c[9]^2 + z*c[4]*c[6]*c[9]*c[11] + (-z + 1)*c[4]*c[6]*c[10]*c[11] + 2*z*c[4]*c[6]*c[11]^2 + c[4]*c[7]*c[9]^2 + 2*c[4]*c[7]*c[9]*c[11] + (z - 1)*c[4]*c[7]*c[10]^2 - 3*z*c[4]*c[7]*c[10]*c[11] + 2*c[4]*c[7]*c[11]^2, c[1]*c[5] - z*c[1]*c[6] - 2*c[1]*c[7] + (z - 1)*c[2]*c[4] + (-z + 1)*c[3]^2, c[1]*c[6]^2 + (-2*z + 2)*c[1]*c[6]*c[7] - z*c[1]*c[7]^2 - c[2]*c[4]*c[7] + c[3]^2*c[7] + z*c[3]*c[4]*c[5] - z*c[3]*c[4]*c[7] - c[4]^2*c[6] + (z - 1)*c[4]^2*c[7], c[1]*c[6]*c[8] + (-z + 1)*c[1]*c[7]*c[8] + (2*z - 2)*c[3]*c[4]*c[8] + (-z + 1)*c[3]*c[6]^2 + z*c[3]*c[6]*c[7] - 2*c[4]^2*c[8] + c[4]*c[6]^2 - z*c[4]*c[7]^2, c[1]*c[6]*c[9] + 2*c[1]*c[7]*c[10] + (-3*z + 3)*c[1]*c[7]*c[11] + (-2*z + 2)*c[2]*c[4]*c[10] + (2*z - 2)*c[3]^2*c[10] - z*c[3]^2*c[11] + (-z + 1)*c[3]*c[4]*c[9] - c[3]*c[4]*c[10] + (z - 1)*c[3]*c[4]*c[11] + z*c[4]^2*c[10] + c[4]^2*c[11], c[1]*c[6]*c[10] + z*c[1]*c[7]*c[11] - z*c[3]*c[4]*c[11] - c[4]^2*c[10], c[1]*c[6]*c[11] + c[1]*c[7]*c[10] + (-2*z + 2)*c[1]*c[7]*c[11] + (-z + 1)*c[2]*c[4]*c[10] + (z - 1)*c[3]^2*c[10] + (z - 1)*c[3]*c[4]*c[11] + z*c[4]^2*c[10], c[1]*c[6]*c[14] + (-z + 1)*c[1]*c[7]*c[14] - z*c[3]*c[7]*c[10] + c[3]*c[7]*c[11] + (z - 1)*c[4]*c[6]*c[9] + z*c[4]*c[7]*c[9] + (-z + 1)*c[4]*c[7]*c[10] + z*c[4]*c[7]*c[11], c[1]*c[7]*c[8]*c[14] + c[1]*c[8]^2*c[11] + 4*z*c[4]^2*c[8]*c[14] - 2*z*c[4]*c[6]^2*c[14] + z*c[4]*c[6]*c[7]*c[13] + c[4]*c[6]*c[7]*c[14] - 3*z*c[4]*c[6]*c[8]*c[10] - 7*c[4]*c[6]*c[8]*c[11] + (z - 1)*c[4]*c[7]^2*c[14] + 2*c[4]*c[7]*c[8]*c[10] + (z - 1)*c[4]*c[7]*c[8]*c[11] + c[6]^3*c[9] + 3*c[6]^3*c[11] + (-z + 1)*c[6]^2*c[7]*c[9] - 3*c[6]^2*c[7]*c[10] + (-z + 1)*c[6]*c[7]^2*c[10] - z*c[6]*c[7]^2*c[11], c[1]*c[7]*c[9] - z*c[1]*c[7]*c[10] - 2*c[1]*c[7]*c[11] - c[2]*c[4]*c[10] + c[3]^2*c[10] - c[3]*c[4]*c[9] + c[3]*c[4]*c[11] + (-z + 1)*c[4]^2*c[10] - z*c[4]^2*c[11], c[1]*c[7]*c[10]^2 + (-2*z + 2)*c[1]*c[7]*c[10]*c[11] - z*c[1]*c[7]*c[11]^2 + (-z + 1)*c[2]*c[4]*c[10]^2 + (z - 1)*c[3]^2*c[10]^2 + (z - 1)*c[3]*c[4]*c[10]*c[11] + z*c[3]*c[4]*c[11]^2 + z*c[4]^2*c[10]^2 + c[4]^2*c[10]*c[11], c[1]*c[7]*c[14]^2 + c[1]*c[8]*c[11]*c[14] + z*c[4]*c[7]*c[10]*c[13] - c[4]*c[7]*c[11]*c[13] + (-z + 1)*c[4]*c[7]*c[11]*c[14] - c[4]*c[8]*c[10]*c[11] + (2*z - 2)*c[4]*c[8]*c[11]^2 + (-z + 1)*c[6]^2*c[11]^2 + 2*z*c[6]*c[7]*c[11]^2 + (z - 1)*c[7]^2*c[10]^2 - 2*z*c[7]^2*c[10]*c[11], c[1]*c[8]^3*c[11] + 4*z*c[4]^2*c[8]^2*c[14] - 4*z*c[4]*c[6]*c[8]^2*c[10] - 8*c[4]*c[6]*c[8]^2*c[11] + (7*z - 7)*c[4]*c[7]^2*c[8]*c[14] + 4*c[4]*c[7]*c[8]^2*c[10] + (-2*z + 2)*c[4]*c[7]*c[8]^2*c[11] - z*c[6]^4*c[14] + z*c[6]^3*c[7]*c[13] + c[6]^3*c[7]*c[14] + c[6]^3*c[8]*c[9] + 3*c[6]^3*c[8]*c[11] - 1/2*c[6]^2*c[7]^2*c[13] + 1/2*(-5*z + 5)*c[6]^2*c[7]^2*c[14] + (-z + 1)*c[6]^2*c[7]*c[8]*c[9] - 3*c[6]^2*c[7]*c[8]*c[10] + (2*z - 2)*c[6]^2*c[7]*c[8]*c[11] + 1/2*(3*z - 3)*c[6]*c[7]^3*c[13] + z*c[6]*c[7]^3*c[14] + 1/2*(-7*z + 7)*c[6]*c[7]^2*c[8]*c[10] - 4*z*c[6]*c[7]^2*c[8]*c[11] - 3/2*c[7]^4*c[14] + 3/2*z*c[7]^3*c[8]*c[10], c[1]*c[8]^2*c[14] + (-4*z + 4)*c[4]*c[7]*c[8]*c[14] - c[4]*c[8]^2*c[10] + (2*z - 2)*c[4]*c[8]^2*c[11] + (2*z - 2)*c[6]^2*c[7]*c[14] + (-z + 1)*c[6]^2*c[8]*c[11] + (-z + 1)*c[6]*c[7]^2*c[13] - z*c[6]*c[7]^2*c[14] + (z - 1)*c[6]*c[7]*c[8]*c[10] + 2*z*c[6]*c[7]*c[8]*c[11] + c[7]^3*c[14] - z*c[7]^2*c[8]*c[10], c[1]*c[8]*c[9] - c[1]*c[8]*c[11] + (-z + 1)*c[3]*c[6]*c[9] + z*c[3]*c[7]*c[9] + (z - 1)*c[4]*c[5]*c[9] + (z - 1)*c[4]*c[7]*c[11], c[1]*c[8]*c[10] + (-z + 1)*c[1]*c[8]*c[11] + c[3]*c[7]*c[9] + c[3]*c[7]*c[11] + z*c[4]*c[5]*c[9] + (z - 1)*c[4]*c[6]*c[11] + (-z + 1)*c[4]*c[7]*c[10] + z*c[4]*c[7]*c[11], c[1]*c[8]*c[14]^2 + (z - 1)*c[4]*c[8]*c[11]*c[14] - 1/2*c[6]^2*c[11]*c[13] + 1/2*(-z + 1)*c[6]^2*c[11]*c[14] + 1/2*(-z + 1)*c[6]*c[7]*c[11]*c[13] + z*c[6]*c[7]*c[11]*c[14] + 1/2*(z - 1)*c[6]*c[8]*c[10]*c[11] - 1/2*c[7]^2*c[11]*c[14] - 1/2*z*c[7]*c[8]*c[10]*c[11], c[1]*c[12] - c[1]*c[14] + (z - 1)*c[3]*c[10] - z*c[3]*c[11] + (-z + 1)*c[4]*c[9] - c[4]*c[10], c[1]*c[13] + (-z + 1)*c[1]*c[14] - c[2]*c[10] - z*c[4]*c[11], c[1]*c[14]^3 + z*c[4]*c[11]*c[13]^2 - c[4]*c[11]*c[13]*c[14] + (-z + 1)*c[4]*c[11]*c[14]^2 + z*c[6]*c[11]^2*c[14] + (z - 1)*c[7]*c[10]*c[11]*c[13] - 2*z*c[7]*c[11]^2*c[13] + c[7]*c[11]^2*c[14] + z*c[8]*c[10]*c[11]^2, c[2]*c[4]*c[13] + z*c[2]*c[7]*c[10] - c[3]^2*c[13] + (z - 1)*c[3]*c[7]*c[10] - z*c[3]*c[7]*c[11] + c[4]*c[6]*c[9] - c[4]*c[6]*c[11] + (-z + 1)*c[4]*c[7]*c[9], c[2]*c[5] - c[2]*c[7] + z*c[3]*c[5] + (z - 1)*c[3]*c[6] - c[4]*c[6] + (z - 1)*c[4]*c[7], c[2]*c[6] + z*c[3]*c[6] - c[3]*c[7] - z*c[4]*c[5] + (z - 1)*c[4]*c[6] + z*c[4]*c[7], c[2]*c[8] + 2*z*c[3]*c[8] + (z - 1)*c[4]*c[8] - z*c[5]*c[6] - c[7]^2, c[2]*c[9] + z*c[3]*c[9] + z*c[3]*c[11] + (z - 1)*c[4]*c[11], c[2]*c[11] + (-z + 1)*c[3]*c[10] + z*c[3]*c[11] + c[4]*c[10], c[2]*c[12] - c[4]*c[13] + z*c[6]*c[9] + z*c[6]*c[11] - z*c[7]*c[10] + c[7]*c[11], c[2]*c[14] + (-z + 1)*c[3]*c[13] + z*c[6]*c[11] - z*c[7]*c[10], c[3]^2*c[8] + 2*z*c[3]*c[4]*c[8] - c[3]*c[5]*c[6] - z*c[3]*c[6]^2 + (z - 1)*c[4]^2*c[8] + c[4]*c[5]*c[7] + (-z + 1)*c[4]*c[6]^2 - z*c[4]*c[6]*c[7] - c[4]*c[7]^2, c[3]*c[5]*c[7] + (z - 1)*c[3]*c[6]^2 + z*c[3]*c[6]*c[7] - c[3]*c[7]^2 + z*c[4]*c[5]^2 + (-z + 1)*c[4]*c[5]*c[6] - 2*z*c[4]*c[5]*c[7] - c[4]*c[6]^2 + (2*z - 2)*c[4]*c[6]*c[7] + z*c[4]*c[7]^2, c[3]*c[5]*c[8] - c[3]*c[7]*c[8] + 2*z*c[4]*c[5]*c[8] + (-z + 1)*c[4]*c[6]*c[8] - 3*z*c[4]*c[7]*c[8] - c[5]^2*c[6] - z*c[5]*c[6]^2 + c[5]*c[6]*c[7] + (z - 1)*c[5]*c[7]^2 - c[6]*c[7]^2 + (-z + 1)*c[7]^3, c[3]*c[6]*c[8] + (-z + 1)*c[3]*c[7]*c[8] + c[4]*c[5]*c[8] - c[4]*c[7]*c[8] - c[5]*c[6]^2 + (z - 1)*c[6]*c[7]^2, c[3]*c[6]*c[10] + z*c[3]*c[7]*c[11] - c[4]*c[6]*c[9] + z*c[4]*c[6]*c[10] + c[4]*c[6]*c[11] + (z - 1)*c[4]*c[7]*c[9], c[3]*c[6]*c[11] + (-z + 1)*c[3]*c[7]*c[9] + c[4]*c[5]*c[9] - z*c[4]*c[6]*c[9] + z*c[4]*c[6]*c[11] - c[4]*c[7]*c[9], c[3]*c[6]*c[13] + c[4]*c[6]*c[14] - c[4]*c[7]*c[13] + (-z + 1)*c[4]*c[7]*c[14] - c[4]*c[8]*c[10] + (z - 1)*c[4]*c[8]*c[11] + z*c[6]*c[7]*c[11] - z*c[7]^2*c[10], c[3]*c[8]*c[9] + (2*z - 2)*c[4]*c[8]*c[10] + 3*z*c[4]*c[8]*c[11] - c[5]*c[6]*c[9] - z*c[6]^2*c[9] - 2*z*c[6]^2*c[11] - 2*c[6]*c[7]*c[9] + 2*z*c[6]*c[7]*c[10] - c[6]*c[7]*c[11] + (z - 1)*c[7]^2*c[9] + (2*z - 2)*c[7]^2*c[11], c[3]*c[8]*c[10] - c[4]*c[8]*c[11] + c[6]^2*c[11] - c[6]*c[7]*c[10], c[3]*c[8]*c[11] + (z - 1)*c[4]*c[8]*c[10] + 2*z*c[4]*c[8]*c[11] - z*c[6]^2*c[9] - z*c[6]^2*c[11] - c[6]*c[7]*c[9] + z*c[6]*c[7]*c[10] - c[6]*c[7]*c[11] + (z - 1)*c[7]^2*c[11], c[3]*c[8]*c[13] - c[4]*c[8]*c[14] + c[6]^2*c[14] - c[6]*c[7]*c[13], c[3]*c[11]*c[13] + (-z + 1)*c[4]*c[10]*c[13] - c[6]*c[10]*c[11] + c[7]*c[10]^2, c[3]*c[12] + z*c[4]*c[14] - c[6]*c[9] + (z - 1)*c[7]*c[11], c[3]*c[14] + (-z + 1)*c[4]*c[13] - c[6]*c[11] + c[7]*c[10], c[4]*c[5]^2*c[8] - 2*z*c[4]*c[5]*c[6]*c[8] - 4*c[4]*c[5]*c[7]*c[8] + (z - 1)*c[4]*c[6]^2*c[8] + 4*z*c[4]*c[6]*c[7]*c[8] + 4*c[4]*c[7]^2*c[8] + (-z + 1)*c[5]^2*c[6]*c[7] + z*c[5]*c[6]^3 + c[5]*c[6]^2*c[7] + (z - 1)*c[5]*c[6]*c[7]^2 - z*c[5]*c[7]^3 + c[6]^2*c[7]^2 + (-z + 1)*c[6]*c[7]^3 + z*c[7]^4, c[4]*c[6]*c[8]*c[14] + (-z + 1)*c[4]*c[7]*c[8]*c[14] - 1/2*c[4]*c[8]^2*c[10] + 1/2*(z - 1)*c[4]*c[8]^2*c[11] - 1/2*c[6]^3*c[14] + 1/4*c[6]^2*c[7]*c[13] + 1/4*(z - 1)*c[6]^2*c[7]*c[14] + 1/4*(-z + 1)*c[6]*c[7]^2*c[13] + 1/4*(z - 1)*c[6]*c[7]*c[8]*c[10] + 1/2*z*c[6]*c[7]*c[8]*c[11] + 1/4*c[7]^3*c[14] - 1/4*z*c[7]^2*c[8]*c[10], c[4]*c[8]*c[9] - z*c[4]*c[8]*c[10] - 2*c[4]*c[8]*c[11] + c[6]^2*c[11] + (-z + 1)*c[6]*c[7]*c[9] - c[6]*c[7]*c[10] - z*c[7]^2*c[11], c[4]*c[8]*c[10]^2 + (-2*z + 2)*c[4]*c[8]*c[10]*c[11] - z*c[4]*c[8]*c[11]^2 + (z - 1)*c[6]^2*c[10]*c[11] + (-z + 1)*c[6]*c[7]*c[10]^2 - c[6]*c[7]*c[11]^2 + c[7]^2*c[10]*c[11], c[4]*c[8]*c[12] - c[4]*c[8]*c[14] - 1/2*z*c[6]^2*c[13] + 1/2*c[6]^2*c[14] + 1/2*c[6]*c[7]*c[13] - 1/2*c[6]*c[8]*c[10] + z*c[7]^2*c[12] + 1/2*z*c[7]^2*c[14] + 1/2*(-z + 1)*c[7]*c[8]*c[10] - z*c[7]*c[8]*c[11], c[4]*c[8]*c[13] + (-z + 1)*c[4]*c[8]*c[14] - 1/2*c[6]^2*c[13] + 1/2*(z - 1)*c[6]^2*c[14] + 1/2*(-z + 1)*c[6]*c[7]*c[13] + 1/2*(z - 1)*c[6]*c[8]*c[10] + 1/2*c[7]^2*c[14] + 1/2*z*c[7]*c[8]*c[10], c[4]*c[8]*c[14]^2 - 1/2*c[6]^2*c[14]^2 + 1/4*c[6]*c[7]*c[13]*c[14] + 1/4*(-z + 1)*c[6]*c[7]*c[14]^2 - 1/4*c[6]*c[8]*c[11]*c[13] + 1/4*(z - 1)*c[6]*c[8]*c[11]*c[14] + 1/4*z*c[7]^2*c[14]^2 + 1/4*(-z + 1)*c[7]*c[8]*c[11]*c[13] + 1/4*z*c[7]*c[8]*c[11]*c[14] + 1/4*(z - 1)*c[8]^2*c[10]*c[11], c[5]*c[10] + c[6]*c[11] - c[7]*c[10] + (-z + 1)*c[7]*c[11], c[5]*c[11] - z*c[6]*c[9] - c[7]*c[9] - c[7]*c[11], c[5]*c[12] + z*c[6]*c[14] - c[8]*c[9] + c[8]*c[11], c[5]*c[13] + c[6]*c[14] - c[7]*c[13] + (-z + 1)*c[7]*c[14], c[5]*c[14] + (-z + 1)*c[6]*c[13] - z*c[8]*c[10] - c[8]*c[11], c[6]*c[10]*c[13] - z*c[6]*c[11]*c[14] + z*c[7]*c[11]*c[13] - c[7]*c[11]*c[14] + (-z + 1)*c[8]*c[10]^2 - z*c[8]*c[10]*c[11], c[6]*c[12] - z*c[6]*c[13] + (-z + 1)*c[7]*c[12] + (-z + 1)*c[7]*c[14] - c[8]*c[10] + (z - 1)*c[8]*c[11], c[6]*c[13]^2 - z*c[6]*c[14]^2 + z*c[7]*c[13]*c[14] - c[7]*c[14]^2 + (-z + 1)*c[8]*c[10]*c[13] - z*c[8]*c[11]*c[13], c[9]*c[10] + (-z + 1)*c[11]^2, c[9]*c[13] + (-z + 1)*c[11]*c[14], c[9]*c[14] - c[11]*c[12], c[10]*c[12] + (-z + 1)*c[11]*c[14], c[10]*c[14] - c[11]*c[13], c[12]*c[13] + (-z + 1)*c[14]^2 ]>,
  <"st093_2211_12", [ c[1]^2*c[7]*c[14] + c[1]^2*c[8]*c[11] + 4*z*c[1]*c[3]*c[7]*c[11] + z*c[1]*c[4]^2*c[14] - 4*c[1]*c[4]*c[7]*c[10] + (-4*z + 4)*c[1]*c[4]*c[7]*c[11] - z*c[2]*c[3]*c[4]*c[10] + (3*z - 3)*c[2]*c[4]^2*c[10] + z*c[3]^3*c[10] + (-3*z + 3)*c[3]^2*c[4]*c[10] - 3*z*c[3]^2*c[4]*c[11] + 2*c[3]*c[4]^2*c[10] + (3*z - 3)*c[3]*c[4]^2*c[11] - 2*z*c[4]^3*c[10] + c[4]^3*c[11], c[1]^2*c[8]^2 + (-6*z + 6)*c[1]*c[4]*c[7]*c[8] - 12*z*c[1]*c[6]*c[7]^2 - 8*c[1]*c[7]^3 + (8*z - 8)*c[2]*c[4]*c[7]^2 + z*c[3]^2*c[6]^2 - 4*c[3]^2*c[6]*c[7] + (-8*z + 8)*c[3]^2*c[7]^2 + (12*z - 12)*c[3]*c[4]^2*c[8] - 4*z*c[3]*c[4]*c[5]*c[6] + (-14*z + 14)*c[3]*c[4]*c[6]^2 - 4*z*c[3]*c[4]*c[6]*c[7] + 4*c[3]*c[4]*c[7]^2 - 8*c[4]^3*c[8] - 8*z*c[4]^2*c[5]^2 + (8*z - 8)*c[4]^2*c[5]*c[6] + 20*z*c[4]^2*c[5]*c[7] + 15*c[4]^2*c[6]^2 + (-16*z + 16)*c[4]^2*c[6]*c[7] - 9*z*c[4]^2*c[7]^2, c[1]^2*c[8]*c[14] + (-z + 1)*c[1]*c[4]*c[7]*c[14] + (z - 1)*c[1]*c[4]*c[8]*c[11] + 4*z*c[1]*c[7]^2*c[10] - 8*c[1]*c[7]^2*c[11] + 4*c[2]*c[4]*c[7]*c[10] - 4*c[3]^2*c[7]*c[10] + (z - 1)*c[3]^2*c[7]*c[11] + z*c[3]*c[4]*c[6]*c[9] + 5*c[3]*c[4]*c[7]*c[11] - z*c[4]^2*c[5]*c[9] + (4*z - 4)*c[4]^2*c[7]*c[10] - z*c[4]^2*c[7]*c[11], c[1]^2*c[14]^2 + (-2*z + 2)*c[1]*c[4]*c[11]*c[14] + 4*z*c[1]*c[7]*c[10]*c[11] + z*c[3]^2*c[10]^2 + (-2*z + 2)*c[3]*c[4]*c[10]^2 - 4*z*c[3]*c[4]*c[10]*c[11] + 3*c[4]^2*c[10]^2 - z*c[4]^2*c[11]^2, c[1]*c[2]*c[7] + (z - 1)*c[1]*c[3]*c[6] + 3*z*c[1]*c[3]*c[7] - c[1]*c[4]*c[6] + (2*z - 2)*c[1]*c[4]*c[7] + (-z + 1)*c[2]^2*c[4] + (z - 1)*c[2]*c[3]^2 + c[2]*c[3]*c[4] + z*c[2]*c[4]^2 - c[3]^3 - z*c[3]^2*c[4], c[1]*c[3]*c[8] + z*c[1]*c[4]*c[8] + 2*c[1]*c[6]*c[7] + (-2*z + 2)*c[1]*c[7]^2 - 2*z*c[2]*c[4]*c[7] + (-z + 1)*c[3]^2*c[6] + 2*z*c[3]^2*c[7] + (2*z - 2)*c[3]*c[4]*c[5] + (-z + 1)*c[3]*c[4]*c[7] - z*c[4]^2*c[6] - c[4]^2*c[7], c[1]*c[4]*c[8]^2*c[11] - z*c[1]*c[7]^3*c[14] - z*c[1]*c[7]^2*c[8]*c[11] + (z - 1)*c[3]*c[7]^3*c[9] + c[3]*c[7]^3*c[10] + (-2*z + 2)*c[3]*c[7]^3*c[11] + 4*z*c[4]^3*c[8]*c[14] - 2*z*c[4]^2*c[6]^2*c[14] - z*c[4]^2*c[6]*c[7]*c[13] + c[4]^2*c[6]*c[7]*c[14] + 3*z*c[4]^2*c[6]*c[8]*c[10] - 7*c[4]^2*c[6]*c[8]*c[11] + (z - 1)*c[4]^2*c[7]^2*c[14] - 3*c[4]^2*c[7]*c[8]*c[10] + (-z + 1)*c[4]^2*c[7]*c[8]*c[11] - c[4]*c[5]*c[7]^2*c[9] - c[4]*c[6]^3*c[9] + 3*c[4]*c[6]^3*c[11] + (z - 1)*c[4]*c[6]^2*c[7]*c[9] + 3*c[4]*c[6]^2*c[7]*c[10] + (z - 1)*c[4]*c[6]^2*c[7]*c[11] - z*c[4]*c[6]*c[7]^2*c[9] + (2*z - 2)*c[4]*c[6]*c[7]^2*c[10] - z*c[4]*c[6]*c[7]^2*c[11] - c[4]*c[7]^3*c[9] + z*c[4]*c[7]^3*c[10] + 2*c[4]*c[7]^3*c[11], c[1]*c[4]*c[8]*c[14] + z*c[1]*c[7]^2*c[14] + z*c[1]*c[7]*c[8]*c[11] + (-z + 1)*c[3]*c[7]^2*c[9] - c[3]*c[7]^2*c[10] + (2*z - 2)*c[3]*c[7]^2*c[11] + c[4]^2*c[8]*c[10] + (2*z - 2)*c[4]^2*c[8]*c[11] + c[4]*c[5]*c[7]*c[9] + (-z + 1)*c[4]*c[6]^2*c[11] + z*c[4]*c[6]*c[7]*c[9] + (-z + 1)*c[4]*c[6]*c[7]*c[10] + c[4]*c[7]^2*c[9] - z*c[4]*c[7]^2*c[10] - 2*c[4]*c[7]^2*c[11], c[1]*c[4]*c[14]^2 - z*c[1]*c[7]*c[11]*c[14] - z*c[1]*c[8]*c[11]^2 + (z - 1)*c[3]*c[7]*c[9]*c[11] + c[3]*c[7]*c[10]*c[11] + (-2*z + 2)*c[3]*c[7]*c[11]^2 + z*c[4]^2*c[10]*c[13] + c[4]^2*c[11]*c[13] + (-z + 1)*c[4]^2*c[11]*c[14] + z*c[4]*c[6]*c[9]^2 - z*c[4]*c[6]*c[9]*c[11] + (z - 1)*c[4]*c[6]*c[10]*c[11] + 2*z*c[4]*c[6]*c[11]^2 + c[4]*c[7]*c[9]^2 - 2*c[4]*c[7]*c[9]*c[11] + (z - 1)*c[4]*c[7]*c[10]^2 + 3*z*c[4]*c[7]*c[10]*c[11] + 2*c[4]*c[7]*c[11]^2, c[1]*c[5] - z*c[1]*c[6] - 2*c[1]*c[7] + (z - 1)*c[2]*c[4] + (-z + 1)*c[3]^2, c[1]*c[6]^2 + (-2*z + 2)*c[1]*c[6]*c[7] - z*c[1]*c[7]^2 - c[2]*c[4]*c[7] + c[3]^2*c[7] + z*c[3]*c[4]*c[5] - z*c[3]*c[4]*c[7] - c[4]^2*c[6] + (z - 1)*c[4]^2*c[7], c[1]*c[6]*c[8] + (-z + 1)*c[1]*c[7]*c[8] + (2*z - 2)*c[3]*c[4]*c[8] + (-z + 1)*c[3]*c[6]^2 + z*c[3]*c[6]*c[7] - 2*c[4]^2*c[8] + c[4]*c[6]^2 - z*c[4]*c[7]^2, c[1]*c[6]*c[9] + 2*c[1]*c[7]*c[10] + (3*z - 3)*c[1]*c[7]*c[11] + (-2*z + 2)*c[2]*c[4]*c[10] + (2*z - 2)*c[3]^2*c[10] + z*c[3]^2*c[11] + (-z + 1)*c[3]*c[4]*c[9] - c[3]*c[4]*c[10] + (-z + 1)*c[3]*c[4]*c[11] + z*c[4]^2*c[10] - c[4]^2*c[11], c[1]*c[6]*c[10] - z*c[1]*c[7]*c[11] + z*c[3]*c[4]*c[11] - c[4]^2*c[10], c[1]*c[6]*c[11] - c[1]*c[7]*c[10] + (-2*z + 2)*c[1]*c[7]*c[11] + (z - 1)*c[2]*c[4]*c[10] + (-z + 1)*c[3]^2*c[10] + (z - 1)*c[3]*c[4]*c[11] - z*c[4]^2*c[10], c[1]*c[6]*c[14] + (-z + 1)*c[1]*c[7]*c[14] + z*c[3]*c[7]*c[10] + c[3]*c[7]*c[11] + (-z + 1)*c[4]*c[6]*c[9] - z*c[4]*c[7]*c[9] + (z - 1)*c[4]*c[7]*c[10] + z*c[4]*c[7]*c[11], c[1]*c[7]*c[8]*c[14] + c[1]*c[8]^2*c[11] + 4*z*c[4]^2*c[8]*c[14] - 2*z*c[4]*c[6]^2*c[14] - z*c[4]*c[6]*c[7]*c[13] + c[4]*c[6]*c[7]*c[14] + 3*z*c[4]*c[6]*c[8]*c[10] - 7*c[4]*c[6]*c[8]*c[11] + (z - 1)*c[4]*c[7]^2*c[14] - 2*c[4]*c[7]*c[8]*c[10] + (z - 1)*c[4]*c[7]*c[8]*c[11] - c[6]^3*c[9] + 3*c[6]^3*c[11] + (z - 1)*c[6]^2*c[7]*c[9] + 3*c[6]^2*c[7]*c[10] + (z - 1)*c[6]*c[7]^2*c[10] - z*c[6]*c[7]^2*c[11], c[1]*c[7]*c[9] - z*c[1]*c[7]*c[10] + 2*c[1]*c[7]*c[11] - c[2]*c[4]*c[10] + c[3]^2*c[10] - c[3]*c[4]*c[9] - c[3]*c[4]*c[11] + (-z + 1)*c[4]^2*c[10] + z*c[4]^2*c[11], c[1]*c[7]*c[10]^2 + (2*z - 2)*c[1]*c[7]*c[10]*c[11] - z*c[1]*c[7]*c[11]^2 + (-z + 1)*c[2]*c[4]*c[10]^2 + (z - 1)*c[3]^2*c[10]^2 + (-z + 1)*c[3]*c[4]*c[10]*c[11] + z*c[3]*c[4]*c[11]^2 + z*c[4]^2*c[10]^2 - c[4]^2*c[10]*c[11], c[1]*c[7]*c[14]^2 + c[1]*c[8]*c[11]*c[14] + z*c[4]*c[7]*c[10]*c[13] + c[4]*c[7]*c[11]*c[13] + (-z + 1)*c[4]*c[7]*c[11]*c[14] + c[4]*c[8]*c[10]*c[11] + (2*z - 2)*c[4]*c[8]*c[11]^2 + (-z + 1)*c[6]^2*c[11]^2 + 2*z*c[6]*c[7]*c[11]^2 + (z - 1)*c[7]^2*c[10]^2 + 2*z*c[7]^2*c[10]*c[11], c[1]*c[8]^3*c[11] + 4*z*c[4]^2*c[8]^2*c[14] + 4*z*c[4]*c[6]*c[8]^2*c[10] - 8*c[4]*c[6]*c[8]^2*c[11] + (7*z - 7)*c[4]*c[7]^2*c[8]*c[14] - 4*c[4]*c[7]*c[8]^2*c[10] + (-2*z + 2)*c[4]*c[7]*c[8]^2*c[11] - z*c[6]^4*c[14] - z*c[6]^3*c[7]*c[13] + c[6]^3*c[7]*c[14] - c[6]^3*c[8]*c[9] + 3*c[6]^3*c[8]*c[11] + 1/2*c[6]^2*c[7]^2*c[13] + 1/2*(-5*z + 5)*c[6]^2*c[7]^2*c[14] + (z - 1)*c[6]^2*c[7]*c[8]*c[9] + 3*c[6]^2*c[7]*c[8]*c[10] + (2*z - 2)*c[6]^2*c[7]*c[8]*c[11] + 1/2*(-3*z + 3)*c[6]*c[7]^3*c[13] + z*c[6]*c[7]^3*c[14] + 1/2*(7*z - 7)*c[6]*c[7]^2*c[8]*c[10] - 4*z*c[6]*c[7]^2*c[8]*c[11] - 3/2*c[7]^4*c[14] - 3/2*z*c[7]^3*c[8]*c[10], c[1]*c[8]^2*c[14] + (-4*z + 4)*c[4]*c[7]*c[8]*c[14] + c[4]*c[8]^2*c[10] + (2*z - 2)*c[4]*c[8]^2*c[11] + (2*z - 2)*c[6]^2*c[7]*c[14] + (-z + 1)*c[6]^2*c[8]*c[11] + (z - 1)*c[6]*c[7]^2*c[13] - z*c[6]*c[7]^2*c[14] + (-z + 1)*c[6]*c[7]*c[8]*c[10] + 2*z*c[6]*c[7]*c[8]*c[11] + c[7]^3*c[14] + z*c[7]^2*c[8]*c[10], c[1]*c[8]*c[9] + c[1]*c[8]*c[11] + (-z + 1)*c[3]*c[6]*c[9] + z*c[3]*c[7]*c[9] + (z - 1)*c[4]*c[5]*c[9] + (-z + 1)*c[4]*c[7]*c[11], c[1]*c[8]*c[10] + (z - 1)*c[1]*c[8]*c[11] + c[3]*c[7]*c[9] - c[3]*c[7]*c[11] + z*c[4]*c[5]*c[9] + (-z + 1)*c[4]*c[6]*c[11] + (-z + 1)*c[4]*c[7]*c[10] - z*c[4]*c[7]*c[11], c[1]*c[8]*c[14]^2 + (z - 1)*c[4]*c[8]*c[11]*c[14] + 1/2*c[6]^2*c[11]*c[13] + 1/2*(-z + 1)*c[6]^2*c[11]*c[14] + 1/2*(z - 1)*c[6]*c[7]*c[11]*c[13] + z*c[6]*c[7]*c[11]*c[14] + 1/2*(-z + 1)*c[6]*c[8]*c[10]*c[11] - 1/2*c[7]^2*c[11]*c[14] + 1/2*z*c[7]*c[8]*c[10]*c[11], c[1]*c[12] + c[1]*c[14] + (z - 1)*c[3]*c[10] + z*c[3]*c[11] + (-z + 1)*c[4]*c[9] - c[4]*c[10], c[1]*c[13] + (z - 1)*c[1]*c[14] - c[2]*c[10] + z*c[4]*c[11], c[1]*c[14]^3 + z*c[4]*c[11]*c[13]^2 + c[4]*c[11]*c[13]*c[14] + (-z + 1)*c[4]*c[11]*c[14]^2 + z*c[6]*c[11]^2*c[14] + (z - 1)*c[7]*c[10]*c[11]*c[13] + 2*z*c[7]*c[11]^2*c[13] + c[7]*c[11]^2*c[14] - z*c[8]*c[10]*c[11]^2, c[2]*c[4]*c[13] + z*c[2]*c[7]*c[10] - c[3]^2*c[13] + (z - 1)*c[3]*c[7]*c[10] + z*c[3]*c[7]*c[11] + c[4]*c[6]*c[9] + c[4]*c[6]*c[11] + (-z + 1)*c[4]*c[7]*c[9], c[2]*c[5] - c[2]*c[7] + z*c[3]*c[5] + (z - 1)*c[3]*c[6] - c[4]*c[6] + (z - 1)*c[4]*c[7], c[2]*c[6] + z*c[3]*c[6] - c[3]*c[7] - z*c[4]*c[5] + (z - 1)*c[4]*c[6] + z*c[4]*c[7], c[2]*c[8] + 2*z*c[3]*c[8] + (z - 1)*c[4]*c[8] - z*c[5]*c[6] - c[7]^2, c[2]*c[9] + z*c[3]*c[9] - z*c[3]*c[11] + (-z + 1)*c[4]*c[11], c[2]*c[11] + (z - 1)*c[3]*c[10] + z*c[3]*c[11] - c[4]*c[10], c[2]*c[12] - c[4]*c[13] + z*c[6]*c[9] - z*c[6]*c[11] - z*c[7]*c[10] - c[7]*c[11], c[2]*c[14] + (z - 1)*c[3]*c[13] + z*c[6]*c[11] + z*c[7]*c[10], c[3]^2*c[8] + 2*z*c[3]*c[4]*c[8] - c[3]*c[5]*c[6] - z*c[3]*c[6]^2 + (z - 1)*c[4]^2*c[8] + c[4]*c[5]*c[7] + (-z + 1)*c[4]*c[6]^2 - z*c[4]*c[6]*c[7] - c[4]*c[7]^2, c[3]*c[5]*c[7] + (z - 1)*c[3]*c[6]^2 + z*c[3]*c[6]*c[7] - c[3]*c[7]^2 + z*c[4]*c[5]^2 + (-z + 1)*c[4]*c[5]*c[6] - 2*z*c[4]*c[5]*c[7] - c[4]*c[6]^2 + (2*z - 2)*c[4]*c[6]*c[7] + z*c[4]*c[7]^2, c[3]*c[5]*c[8] - c[3]*c[7]*c[8] + 2*z*c[4]*c[5]*c[8] + (-z + 1)*c[4]*c[6]*c[8] - 3*z*c[4]*c[7]*c[8] - c[5]^2*c[6] - z*c[5]*c[6]^2 + c[5]*c[6]*c[7] + (z - 1)*c[5]*c[7]^2 - c[6]*c[7]^2 + (-z + 1)*c[7]^3, c[3]*c[6]*c[8] + (-z + 1)*c[3]*c[7]*c[8] + c[4]*c[5]*c[8] - c[4]*c[7]*c[8] - c[5]*c[6]^2 + (z - 1)*c[6]*c[7]^2, c[3]*c[6]*c[10] - z*c[3]*c[7]*c[11] - c[4]*c[6]*c[9] + z*c[4]*c[6]*c[10] - c[4]*c[6]*c[11] + (z - 1)*c[4]*c[7]*c[9], c[3]*c[6]*c[11] + (z - 1)*c[3]*c[7]*c[9] - c[4]*c[5]*c[9] + z*c[4]*c[6]*c[9] + z*c[4]*c[6]*c[11] + c[4]*c[7]*c[9], c[3]*c[6]*c[13] - c[4]*c[6]*c[14] - c[4]*c[7]*c[13] + (z - 1)*c[4]*c[7]*c[14] - c[4]*c[8]*c[10] + (-z + 1)*c[4]*c[8]*c[11] - z*c[6]*c[7]*c[11] - z*c[7]^2*c[10], c[3]*c[8]*c[9] + (2*z - 2)*c[4]*c[8]*c[10] - 3*z*c[4]*c[8]*c[11] - c[5]*c[6]*c[9] - z*c[6]^2*c[9] + 2*z*c[6]^2*c[11] - 2*c[6]*c[7]*c[9] + 2*z*c[6]*c[7]*c[10] + c[6]*c[7]*c[11] + (z - 1)*c[7]^2*c[9] + (-2*z + 2)*c[7]^2*c[11], c[3]*c[8]*c[10] + c[4]*c[8]*c[11] - c[6]^2*c[11] - c[6]*c[7]*c[10], c[3]*c[8]*c[11] + (-z + 1)*c[4]*c[8]*c[10] + 2*z*c[4]*c[8]*c[11] + z*c[6]^2*c[9] - z*c[6]^2*c[11] + c[6]*c[7]*c[9] - z*c[6]*c[7]*c[10] - c[6]*c[7]*c[11] + (z - 1)*c[7]^2*c[11], c[3]*c[8]*c[13] + c[4]*c[8]*c[14] - c[6]^2*c[14] - c[6]*c[7]*c[13], c[3]*c[11]*c[13] + (z - 1)*c[4]*c[10]*c[13] - c[6]*c[10]*c[11] - c[7]*c[10]^2, c[3]*c[12] - z*c[4]*c[14] - c[6]*c[9] + (-z + 1)*c[7]*c[11], c[3]*c[14] + (z - 1)*c[4]*c[13] - c[6]*c[11] - c[7]*c[10], c[4]*c[5]^2*c[8] - 2*z*c[4]*c[5]*c[6]*c[8] - 4*c[4]*c[5]*c[7]*c[8] + (z - 1)*c[4]*c[6]^2*c[8] + 4*z*c[4]*c[6]*c[7]*c[8] + 4*c[4]*c[7]^2*c[8] + (-z + 1)*c[5]^2*c[6]*c[7] + z*c[5]*c[6]^3 + c[5]*c[6]^2*c[7] + (z - 1)*c[5]*c[6]*c[7]^2 - z*c[5]*c[7]^3 + c[6]^2*c[7]^2 + (-z + 1)*c[6]*c[7]^3 + z*c[7]^4, c[4]*c[6]*c[8]*c[14] + (-z + 1)*c[4]*c[7]*c[8]*c[14] + 1/2*c[4]*c[8]^2*c[10] + 1/2*(z - 1)*c[4]*c[8]^2*c[11] - 1/2*c[6]^3*c[14] - 1/4*c[6]^2*c[7]*c[13] + 1/4*(z - 1)*c[6]^2*c[7]*c[14] + 1/4*(z - 1)*c[6]*c[7]^2*c[13] + 1/4*(-z + 1)*c[6]*c[7]*c[8]*c[10] + 1/2*z*c[6]*c[7]*c[8]*c[11] + 1/4*c[7]^3*c[14] + 1/4*z*c[7]^2*c[8]*c[10], c[4]*c[8]*c[9] - z*c[4]*c[8]*c[10] + 2*c[4]*c[8]*c[11] - c[6]^2*c[11] + (-z + 1)*c[6]*c[7]*c[9] - c[6]*c[7]*c[10] + z*c[7]^2*c[11], c[4]*c[8]*c[10]^2 + (2*z - 2)*c[4]*c[8]*c[10]*c[11] - z*c[4]*c[8]*c[11]^2 + (-z + 1)*c[6]^2*c[10]*c[11] + (-z + 1)*c[6]*c[7]*c[10]^2 - c[6]*c[7]*c[11]^2 - c[7]^2*c[10]*c[11], c[4]*c[8]*c[12] + c[4]*c[8]*c[14] - 1/2*z*c[6]^2*c[13] - 1/2*c[6]^2*c[14] + 1/2*c[6]*c[7]*c[13] - 1/2*c[6]*c[8]*c[10] + z*c[7]^2*c[12] - 1/2*z*c[7]^2*c[14] + 1/2*(-z + 1)*c[7]*c[8]*c[10] + z*c[7]*c[8]*c[11], c[4]*c[8]*c[13] + (z - 1)*c[4]*c[8]*c[14] - 1/2*c[6]^2*c[13] + 1/2*(-z + 1)*c[6]^2*c[14] + 1/2*(-z + 1)*c[6]*c[7]*c[13] + 1/2*(z - 1)*c[6]*c[8]*c[10] - 1/2*c[7]^2*c[14] + 1/2*z*c[7]*c[8]*c[10], c[4]*c[8]*c[14]^2 - 1/2*c[6]^2*c[14]^2 - 1/4*c[6]*c[7]*c[13]*c[14] + 1/4*(-z + 1)*c[6]*c[7]*c[14]^2 + 1/4*c[6]*c[8]*c[11]*c[13] + 1/4*(z - 1)*c[6]*c[8]*c[11]*c[14] + 1/4*z*c[7]^2*c[14]^2 + 1/4*(z - 1)*c[7]*c[8]*c[11]*c[13] + 1/4*z*c[7]*c[8]*c[11]*c[14] + 1/4*(-z + 1)*c[8]^2*c[10]*c[11], c[5]*c[10] - c[6]*c[11] - c[7]*c[10] + (z - 1)*c[7]*c[11], c[5]*c[11] + z*c[6]*c[9] + c[7]*c[9] - c[7]*c[11], c[5]*c[12] - z*c[6]*c[14] - c[8]*c[9] - c[8]*c[11], c[5]*c[13] - c[6]*c[14] - c[7]*c[13] + (z - 1)*c[7]*c[14], c[5]*c[14] + (z - 1)*c[6]*c[13] + z*c[8]*c[10] - c[8]*c[11], c[6]*c[10]*c[13] - z*c[6]*c[11]*c[14] - z*c[7]*c[11]*c[13] - c[7]*c[11]*c[14] + (-z + 1)*c[8]*c[10]^2 + z*c[8]*c[10]*c[11], c[6]*c[12] - z*c[6]*c[13] + (-z + 1)*c[7]*c[12] + (z - 1)*c[7]*c[14] - c[8]*c[10] + (-z + 1)*c[8]*c[11], c[6]*c[13]^2 - z*c[6]*c[14]^2 - z*c[7]*c[13]*c[14] - c[7]*c[14]^2 + (-z + 1)*c[8]*c[10]*c[13] + z*c[8]*c[11]*c[13], c[9]*c[10] + (-z + 1)*c[11]^2, c[9]*c[13] + (-z + 1)*c[11]*c[14], c[9]*c[14] - c[11]*c[12], c[10]*c[12] + (-z + 1)*c[11]*c[14], c[10]*c[14] - c[11]*c[13], c[12]*c[13] + (-z + 1)*c[14]^2 ]>,
  <"st093_2211_2", [ c[2] + (-z + 1)*c[4], c[3] + z*c[4], c[5] - c[7], c[6] + (-z + 1)*c[7], c[9] + c[11], c[10] + (z - 1)*c[11], c[12] + c[14], c[13] + (z - 1)*c[14] ]>,
  <"st093_2211_5", [ c[1]*c[6] + (z - 1)*c[1]*c[7] + (-z + 1)*c[3]*c[4] - c[4]^2, c[1]*c[8] - c[4]*c[6], c[1]*c[14] + (-z + 1)*c[4]*c[11], c[2] + (-z + 1)*c[4], c[3]*c[8] - z*c[4]*c[8] + z*c[6]^2 - c[6]*c[7], c[3]*c[14] - z*c[4]*c[14] - c[6]*c[11] + (-z + 1)*c[7]*c[11], c[5] + z*c[6], c[6]*c[14] + (-z + 1)*c[8]*c[11], c[9] - c[11], c[10] + (-z + 1)*c[11], c[12] - c[14], c[13] + (-z + 1)*c[14] ]>,
  <"st093_2211_6", [ c[1]*c[6] + (z - 1)*c[1]*c[7] + (-z + 1)*c[3]*c[4] - c[4]^2, c[1]*c[8] - c[4]*c[6], c[1]*c[14] + (-z + 1)*c[4]*c[11], c[2] + (-z + 1)*c[4], c[3]*c[8] - z*c[4]*c[8] + z*c[6]^2 - c[6]*c[7], c[3]*c[14] - z*c[4]*c[14] - c[6]*c[11] + (-z + 1)*c[7]*c[11], c[5] + z*c[6], c[6]*c[14] + (-z + 1)*c[8]*c[11], c[9] + c[11], c[10] + (z - 1)*c[11], c[12] + c[14], c[13] + (z - 1)*c[14] ]>,
  <"st093_2211_8", [ R | c[1]*c[6] + (z - 1)*c[1]*c[7] + (-z + 1)*c[3]*c[4] - c[4]^2, c[1]*c[8] - c[4]*c[6], c[2] + (-z + 1)*c[4], c[3]*c[8] - z*c[4]*c[8] + z*c[6]^2 - c[6]*c[7], c[3]*c[13] + z*c[4]*c[13] - c[6]*c[10] + (z - 1)*c[7]*c[10], c[3]*c[14] + z*c[4]*c[14] - c[6]*c[11] + (z - 1)*c[7]*c[11], c[4]*c[8]*c[13] - 1/2*c[6]^2*c[13] + 1/2*(-z + 1)*c[6]*c[7]*c[13] + 1/2*(z - 1)*c[6]*c[8]*c[10] + 1/2*z*c[7]*c[8]*c[10], c[4]*c[8]*c[14] - 1/2*c[6]^2*c[14] + 1/2*(-z + 1)*c[6]*c[7]*c[14] + 1/2*(z - 1)*c[6]*c[8]*c[11] + 1/2*z*c[7]*c[8]*c[11], c[5] + z*c[6], c[9] - z*c[10], c[10]^2 - z*c[11]^2, c[10]*c[13] - z*c[11]*c[14], c[10]*c[14] - c[11]*c[13], c[12] - z*c[13], c[13]^2 - z*c[14]^2 ]> *];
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
// ---- stage I tail: isomorphism / family identification / automorphism twists
// (fromClaude/isomorphism_and_families.md, sections 1-3.1).  Appended to a stage-C
// candidate job (DoHilbert := false; template's final quit removed, so the generic
// point pt over Ft, etaF, zImg, sImg, omega, dimQ are available).  The header also
// defines Others = [* <name, Gens_B> *]: every candidate component of this stratum
// (including this one), Gens_B in the same ring R.
// Strata are distinct up to S4 relabelling and Galois (strata.py), and with distinct
// eigenvalues an isomorphism is diagonal (repeated: block diagonal, connected), and
// components are torus-stable.  So families can only coincide inside one stratum,
// through a permutation pi of the generators stabilising the atom set, and/or a
// Galois conjugation sigma_k: z -> z^k (the same family over Q, a different one over C).
// CONTAINMENT TEST (A in sigma_k pi^-1 Y_B): transport the generic twisted superpotential
// omega_A: omega'[pi(w)] = omega_A[w], eta'[pi(i)] = eta_A[i]; the stratum parameters s'
// of B with z^(k E) s'^P = eta' (P has an integer right inverse: its rows extend to a
// unimodular matrix), none if eta' is not on the (conjugated) stratum; c'_j =
// omega'[Words[j]]; then all sigma_k(Gens_B) vanish at (s', c').  Equal dimension
// => the same component (Lemma 2.1).
// TWISTS (3.1): tau = diag(t) is an automorphism iff t^content(w) is constant on the
// live words.  Normalise t_D = 1 (scalars twist trivially): G = Hom(Z^(D-1)/L', G_m),
// L' = (content(w) - content(w0))[1..D-1].  Twisted superpotential (a*b = a tau(b)):
// omega^tau[w] = omega[w] t_w2^-1 t_w3^-2 t_w4^-3 (checked: lies in R^tau (x) V (x) V etc.);
// eta^tau is RECOMPUTED from omega^tau by the rotation rule
// omega[rot w] = omega[w] eta[w_D], rot w = [w_D] cat w[1..D-1], then the containment
// test.  Only twists with values in K (roots of unity of order dividing #TorsionSubgroup
// of K^*) are done here; the others go to strata with a larger N (reported).
// MODULI CHECK (1.3): rank of the Jacobian of the Lambda-monomials c^m (complete
// invariants of the torus orbit on the support) = moduli.
tI := Realtime();
Dd := D;
cont := func< w | [ #[p : p in [1..Dd] | w[p] eq i] : i in [1..Dd] ] >;
CS := { cont(Words[k]) : k in [1..NC] };
Stab := [ pi : pi in Sym(D) | { [ cont(Words[k])[i^(pi^-1)] : i in [1..D] ] : k in [1..NC] } eq CS ];
rotw := func< w | [w[D]] cat w[1..D-1] >;
AllRot := {};
for k in [1..NC] do w := Words[k]; for st in [1..D] do Include(~AllRot, w); w := rotw(w); end for; end for;
if not assigned K1 then K1 := K; end if;    // BINOMIAL: Ft is over the extension K1 of K
toFt := func< x | Ft!(K1!x) >;
sigmas := [ k : k in [1..Max(N,1)] | Gcd(k, Max(N,1)) eq 1 ];
if Degree(K) eq 1 then sigHom := func< k, x | x >;
else sigHom := func< k, x | (hom< K -> K | z^k >)(x) >; end if;
if m gt 0 then
    PM := Matrix(Integers(), m, D, P);
    Qinv := Transpose(Solution(Transpose(PM), IdentityMatrix(Integers(), m)));   // PM * Qinv = I
else
    Qinv := IdentityMatrix(Integers(), D);   // unused (m = 0), must be declared
end if;
live := [ k : k in [1..NC] | pt[k] ne 0 ];
printf "ISUPPORT %o %o\n", label, live;
printf "IETA %o %o\n", label, etaF;

// evaluate x in F = K(s) at s := sp, after sigma_k on the K-coefficients
function EvalF(x, k, sp)
    if m eq 0 then return toFt(sigHom(k, x)); end if;
    ev := func< f | &+[ Ft | toFt(sigHom(k, cs[i])) * &*[ Ft | sp[j]^Degree(ms[i], j) : j in [1..m] ] : i in [1..#cs] ]
                    where cs, ms := CoefficientsAndMonomials(f) >;
    return ev(Numerator(x)) / ev(Denominator(x));
end function;

// is the point (eta', omega') in sigma_k(Y_B)?  returns status string
function Contained(etap, omp, k, GensB)
    zk := zImg^k;
    sp := [];
    if m gt 0 then
        y := [ etap[i] / zk^E[i] : i in [1..D] ];
        sp := [ &*[ Ft | y[i]^Qinv[i, j] : i in [1..D] ] : j in [1..m] ];
    end if;
    if exists{ i : i in [1..D] | zk^E[i] * &*[ Ft | sp[j]^P[j][i] : j in [1..m] ] ne etap[i] } then
        return "eta_off_stratum";
    end if;
    if exists{ w : w in Keys(omp) | omp[w] ne 0 and w notin AllRot } then return "support_off_stratum"; end if;
    cp := [ IsDefined(omp, Words[j]) select omp[Words[j]] else Ft!0 : j in [1..NC] ];
    for g in GensB do
        cs, ms := CoefficientsAndMonomials(g);
        val := &+[ Ft | EvalF(cs[i], k, sp) * &*[ Ft | cp[j]^Degree(ms[i], c[j]) : j in [1..NC] ] : i in [1..#cs] ];
        if val ne 0 then return "not_contained"; end if;
    end for;
    return "CONTAINED";
end function;

// relabel a (eta, omega) pair by pi
function Relabel(eta0, om0, pi)
    etap := [ Ft!0 : i in [1..D] ];
    for i in [1..D] do etap[i^pi] := eta0[i]; end for;
    omp := AssociativeArray();
    for w in Keys(om0) do omp[[ w[p]^pi : p in [1..D] ]] := om0[w]; end for;
    return etap, omp;
end function;

dimsB := [ Dimension(ideal< R | t[2] >) : t in Others ];
printf "ISTAB %o stabiliser %o, galois %o, dimQ %o, others %o dims %o\n", label, [ [ i^pi : i in [1..D] ] : pi in Stab ], sigmas, dimQ,
    [ t[1] : t in Others ], dimsB;

procedure TestAll(tag, eta0, om0, ~hits)
    for bi in [1..#Others] do
        if dimsB[bi] ne dimQ then continue; end if;
        for pi in Stab do
            etap, omp := Relabel(eta0, om0, pi);
            for k in sigmas do
                st := Contained(etap, omp, k, Others[bi][2]);
                if st eq "CONTAINED" then
                    Append(~hits, Others[bi][1]);
                    printf "ISAME %o %o %o pi=%o k=%o\n", label, tag, Others[bi][1], [ i^pi : i in [1..D] ], k;
                end if;
            end for;
        end for;
    end for;
end procedure;

hits := [];
TestAll("id", etaF, omega, ~hits);
printf "IFAMILY %o matches %o (%.1os)\n", label, Setseq(Set(hits)), Realtime(tI);

// ---------- automorphism twists
Lp := [ [ cont(Words[k])[i] - cont(Words[live[1]])[i] : i in [1..D-1] ] : k in live ];
LpM := Matrix(Integers(), #Lp, D-1, &cat Lp);
SmL := SmithForm(LpM);
rL := Rank(SmL);
if rL lt D-1 then
    printf "ITWIST %o G positive-dimensional (rank L = %o)\n", label, rL;
else
    invs := [ Abs(SmL[i,i]) : i in [1..D-1] ];
    e := Lcm(invs); ordG := &*invs;
    wK := N mod 2 eq 1 select 2*N else N;          // roots of unity in K = Q(zeta_N)
    printf "ITWIST %o G finite: invariants %o, order %o (mod scalars: /gcd with 4), exponent %o, K has mu_%o\n",
        label, invs, ordG, e, wK;
    if e gt 1 and wK mod e eq 0 then
        // a primitive e-th root of unity in Ft: (-z)^(wK/e) if N odd, z^(N/e) if N even
        rootK := N mod 2 eq 1 select -zImg else zImg;
        ze := rootK^(wK div e);
        seen := {};
        for a in CartesianPower([0..e-1], D-1) do
            av := [ a[i] : i in [1..D-1] ];
            if exists{ v : v in Lp | (&+[ av[i]*v[i] : i in [1..D-1] ]) mod e ne 0 } then continue; end if;
            if forall{ x : x in av | x eq 0 } then continue; end if;
            t := [ ze^av[i] : i in [1..D-1] ] cat [ Ft!1 ];
            omt := AssociativeArray();
            for w in Keys(omega) do
                omt[w] := omega[w] / (t[w[2]] * t[w[3]]^2 * t[w[4]]^3);
            end for;
            // recompute eta from the rotation rule
            etat := [ Ft!0 : i in [1..D] ]; ok := true;
            for w in Keys(omt) do
                if omt[w] eq 0 then continue; end if;
                w2 := rotw(w);
                if not IsDefined(omt, w2) then ok := false; break; end if;
                r := omt[w2] / omt[w];
                if etat[w[D]] eq 0 then etat[w[D]] := r; elif etat[w[D]] ne r then ok := false; break; end if;
            end for;
            if not ok or exists{ x : x in etat | x eq 0 } then
                printf "ITWISTED %o t=zeta_%o^%o NOT_TWISTED_CYCLIC\n", label, e, av; continue;
            end if;
            ratio := [ etat[i] / etaF[i] : i in [1..D] ];
            hits := [];
            TestAll(Sprintf("tw%o", av), etat, omt, ~hits);
            printf "ITWISTED %o t=zeta_%o^%o eta_ratio=%o matches %o\n", label, e, av, ratio, Setseq(Set(hits));
        end for;
    end if;
end if;

// ---------- Lambda-invariants: Jacobian rank = moduli
C5 := Matrix(Integers(), #live, D+1, &cat[ cont(Words[k]) cat [1] : k in live ]);
Lam := Basis(Kernel(C5));                   // m with sum m_k (content_k, 1) = 0
invs := [ &*[ Ft | pt[live[j]]^(Integers()!v[j]) : j in [1..#live] ] : v in Lam ];
lrank := #invs eq 0 select 0 else
    Rank(Matrix(Ft, #invs, Rank(Ft), [ Derivative(invs[i], j) : j in [1..Rank(Ft)], i in [1..#invs] ]));
printf "ILAMBDA %o rank_Lambda=%o jacobian_rank_wrt_Ft_vars=%o method=%o (moduli of the fibre expected; BINOMIAL: + the s directions)\n", label, #Lam, lrank, method;
printf "IDONE %o (%.1os)\n", label, Realtime(tI);
quit;
