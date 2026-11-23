load "SolvePipeline.m";
DoHilbert := false;
D := 4; NR := 16; NRel := 6;
StratumId := 96; Combo := "2211"; CompId := 21;
N := 16; E := [9, 1, 13, 1]; P := []; NC := 15;
Words := [[3, 4, 4, 4],[2, 3, 4, 4],[2, 4, 3, 4],[2, 4, 4, 3],[2, 2, 3, 4],[2, 2, 4, 3],[2, 3, 2, 4],[2, 2, 2, 3],[1, 3, 3, 3],[1, 1, 3, 4],[1, 1, 4, 3],[1, 3, 1, 4],[1, 1, 2, 3],[1, 1, 3, 2],[1, 2, 1, 3]];
Entries := [<12,16,1,[0, 0, 0, 0]>,<16,12,1,[0, 0, 0, 1]>,<16,15,1,[0, 0, 0, 2]>,<15,16,1,[0, 0, 0, 3]>,<8,12,2,[0, 0, 0, 0]>,<16,7,2,[0, 0, 0, 1]>,<15,14,2,[0, 0, 0, 2]>,<10,16,2,[0, 0, 1, 2]>,<8,15,3,[0, 0, 0, 0]>,<15,8,3,[0, 0, 0, 1]>,<12,14,3,[0, 0, 1, 1]>,<14,12,3,[0, 0, 1, 2]>,<7,16,4,[0, 0, 0, 0]>,<12,8,4,[0, 0, 1, 0]>,<16,10,4,[0, 0, 1, 1]>,<14,15,4,[0, 0, 1, 2]>,<8,7,5,[0, 0, 0, 0]>,<15,6,5,[0, 0, 0, 1]>,<10,14,5,[0, 0, 1, 1]>,<6,12,5,[0, 1, 1, 1]>,<7,8,6,[0, 0, 0, 0]>,<12,6,6,[0, 0, 1, 0]>,<14,10,6,[0, 0, 1, 1]>,<6,15,6,[0, 1, 1, 1]>,<8,10,7,[0, 0, 0, 0]>,<14,7,7,[0, 0, 0, 1]>,<7,14,7,[0, 1, 0, 1]>,<10,8,7,[0, 1, 1, 1]>,<7,6,8,[0, 0, 0, 0]>,<10,6,8,[0, 0, 1, 0]>,<6,10,8,[0, 1, 1, 0]>,<6,7,8,[0, 2, 1, 0]>,<3,11,9,[0, 0, 0, 0]>,<11,3,9,[0, 0, 1, 0]>,<11,9,9,[0, 0, 2, 0]>,<9,11,9,[0, 0, 3, 0]>,<4,3,10,[0, 0, 0, 0]>,<15,1,10,[0, 0, 0, 1]>,<9,13,10,[0, 0, 1, 1]>,<1,12,10,[1, 0, 1, 1]>,<3,4,11,[0, 0, 0, 0]>,<12,1,11,[0, 0, 1, 0]>,<13,9,11,[0, 0, 1, 1]>,<1,15,11,[1, 0, 1, 1]>,<4,9,12,[0, 0, 0, 0]>,<13,3,12,[0, 0, 0, 1]>,<3,13,12,[1, 0, 0, 1]>,<9,4,12,[1, 0, 1, 1]>,<3,2,13,[0, 0, 0, 0]>,<10,1,13,[0, 0, 1, 0]>,<5,9,13,[0, 1, 1, 0]>,<1,7,13,[1, 1, 1, 0]>,<2,3,14,[0, 0, 0, 0]>,<7,1,14,[0, 1, 0, 0]>,<9,5,14,[0, 1, 1, 0]>,<1,10,14,[1, 1, 1, 0]>,<3,5,15,[0, 0, 0, 0]>,<9,2,15,[0, 0, 1, 0]>,<2,9,15,[1, 0, 1, 0]>,<5,3,15,[1, 1, 1, 0]>];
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
Gens := [ R | c[9], c[13]*c[14]+(z^1)^7*c[15]^2, c[12]*c[14]-(z^1)^6*c[10]*c[15], c[11]*c[14]+(z^1)*c[12]*c[15], c[6]*c[14]-(z^1)^2*c[7]*c[14]-c[5]*c[15]+(z^1)*c[7]*c[15], c[2]*c[14]+(z^1)^7*c[3]*c[14]-(z^1)^6*c[3]*c[15]+(z^1)^5*c[4]*c[15], c[12]*c[13]-(z^1)^6*c[11]*c[15], c[10]*c[13]+(z^1)*c[12]*c[15], c[5]*c[13]-(z^1)*c[7]*c[13]+(z^1)^7*c[6]*c[15]+(z^1)*c[7]*c[15], c[3]*c[13]+(z^1)^7*c[4]*c[13]+(z^1)*c[2]*c[15]-c[3]*c[15], c[10]*c[11]-(z^1)^3*c[12]^2, c[8]*c[11]-(z^1)^2*c[8]*c[12]-c[6]*c[13]-(z^1)*c[5]*c[15], c[7]*c[11]-c[6]*c[12]+(z^1)^6*c[4]*c[13]+(z^1)^7*c[3]*c[15], c[5]*c[11]-(z^1)^3*c[7]*c[12]+(z^1)^7*c[4]*c[13]-c[3]*c[15], c[3]*c[11]+(z^1)^7*c[4]*c[11]-(z^1)^3*c[2]*c[12]+(z^1)^2*c[3]*c[12], c[2]*c[11]-c[4]*c[12]-(z^1)*c[1]*c[13]-(z^1)*c[1]*c[15], c[8]*c[10]-(z^1)*c[8]*c[12]-(z^1)*c[5]*c[14]+(z^1)^7*c[6]*c[15], c[7]*c[10]-c[5]*c[12]+(z^1)^7*c[3]*c[14]+(z^1)^5*c[4]*c[15], c[6]*c[10]-(z^1)^3*c[7]*c[12]-(z^1)*c[3]*c[14]+(z^1)^7*c[4]*c[15], c[4]*c[10]-(z^1)^3*c[2]*c[12]-(z^1)^3*c[1]*c[14]-(z^1)^2*c[1]*c[15], c[2]*c[10]+(z^1)^7*c[3]*c[10]-c[3]*c[12]-(z^1)^7*c[4]*c[12], c[5]*c[6]-(z^1)^3*c[7]^2+(z^1)*c[2]*c[8]-2*c[3]*c[8]-(z^1)^7*c[4]*c[8], c[4]*c[5]+(z^1)*c[2]*c[6]-c[3]*c[6]-(z^1)^7*c[4]*c[6]-(z^1)^2*c[3]*c[7]-(z^1)*c[4]*c[7], c[2]*c[5]+(z^1)^7*c[3]*c[5]-(z^1)^6*c[3]*c[6]+(z^1)^5*c[4]*c[6]-(z^1)*c[2]*c[7]-(z^1)^7*c[4]*c[7], c[3]^2-c[2]*c[4]-(z^1)^2*c[1]*c[5]-(z^1)*c[1]*c[6]+2*(z^1)^3*c[1]*c[7], c[7]^2*c[14]+(z^1)^4*c[4]*c[8]*c[14]-(z^1)^6*c[5]*c[7]*c[15]+(z^1)^5*c[2]*c[8]*c[15]-(z^1)^4*c[3]*c[8]*c[15]+(z^1)^3*c[4]*c[8]*c[15], c[5]*c[7]*c[14]+(z^1)^6*c[3]*c[8]*c[14]-(z^1)^6*c[5]^2*c[15]+(z^1)^6*c[2]*c[8]*c[15], c[3]*c[7]*c[14]-c[1]*c[8]*c[14]-(z^1)^6*c[3]*c[5]*c[15]+(z^1)^6*c[2]*c[6]*c[15]-(z^1)^6*c[4]*c[7]*c[15]+(z^1)^7*c[1]*c[8]*c[15], c[3]*c[4]*c[14]-(z^1)^4*c[1]*c[7]*c[14]-(z^1)^6*c[4]^2*c[15]-(z^1)*c[1]*c[6]*c[15], c[7]^2*c[13]+(z^1)^6*c[2]*c[8]*c[13]-(z^1)^6*c[6]*c[7]*c[15]+(z^1)^6*c[2]*c[8]*c[15]-(z^1)^5*c[3]*c[8]*c[15]+(z^1)^4*c[4]*c[8]*c[15], c[6]*c[7]*c[13]+(z^1)^6*c[4]*c[8]*c[13]-(z^1)^6*c[6]^2*c[15]+c[2]*c[8]*c[15]+(z^1)^7*c[3]*c[8]*c[15]+(z^1)^6*c[4]*c[8]*c[15], c[4]*c[7]*c[13]-(z^1)*c[1]*c[8]*c[13]+c[2]*c[6]*c[15]-(z^1)^6*c[4]*c[6]*c[15]-c[4]*c[7]*c[15]-(z^1)*c[1]*c[8]*c[15], c[2]*c[6]*c[13]-(z^1)*c[1]*c[8]*c[13]+2*c[2]*c[6]*c[15]+(z^1)^7*c[3]*c[6]*c[15]-2*(z^1)^6*c[4]*c[6]*c[15]+(z^1)^2*c[2]*c[7]*c[15]-(z^1)*c[3]*c[7]*c[15]-2*c[4]*c[7]*c[15]-(z^1)*c[1]*c[8]*c[15], c[4]^2*c[13]-(z^1)^3*c[1]*c[6]*c[13]+(z^1)*c[3]*c[4]*c[15]-(z^1)^5*c[1]*c[7]*c[15], c[2]*c[4]*c[13]-(z^1)^3*c[1]*c[7]*c[13]+(z^1)*c[2]*c[3]*c[15]-(z^1)^2*c[1]*c[5]*c[15], c[6]*c[8]*c[12]-(z^1)^2*c[7]*c[8]*c[12]-(z^1)^6*c[6]^2*c[15]-(z^1)*c[5]*c[7]*c[15]+c[2]*c[8]*c[15]+(z^1)^6*c[4]*c[8]*c[15], c[5]*c[8]*c[12]-(z^1)*c[7]*c[8]*c[12]-(z^1)^7*c[5]^2*c[15]+(z^1)^7*c[6]*c[7]*c[15]+(z^1)^7*c[2]*c[8]*c[15]-(z^1)^5*c[4]*c[8]*c[15], c[3]*c[8]*c[12]+(z^1)^7*c[4]*c[8]*c[12]-(z^1)^7*c[3]*c[5]*c[15]+(z^1)^7*c[2]*c[6]*c[15], c[2]*c[8]*c[12]+(z^1)^6*c[4]*c[8]*c[12]-(z^1)^6*c[3]*c[5]*c[15]+2*(z^1)^6*c[2]*c[6]*c[15]+(z^1)^4*c[4]*c[6]*c[15]-(z^1)^7*c[3]*c[7]*c[15]-(z^1)^6*c[4]*c[7]*c[15], c[3]*c[6]*c[12]+(z^1)^7*c[4]*c[6]*c[12]-(z^1)^3*c[2]*c[7]*c[12]+(z^1)^2*c[3]*c[7]*c[12]+(z^1)*c[1]*c[5]*c[15]+c[1]*c[6]*c[15]-2*(z^1)^2*c[1]*c[7]*c[15], c[2]*c[6]*c[12]-c[4]*c[7]*c[12]+c[1]*c[5]*c[15]-(z^1)*c[1]*c[7]*c[15], c[2]*c[3]*c[12]+(z^1)^5*c[4]^2*c[12]-(z^1)*c[1]*c[5]*c[12]+c[1]*c[6]*c[12]-(z^1)^7*c[1]*c[3]*c[15]+(z^1)^6*c[1]*c[4]*c[15], c[2]^2*c[12]+(z^1)^5*c[3]*c[4]*c[12]-c[1]*c[5]*c[12]-(z^1)^7*c[1]*c[6]*c[12]-(z^1)^7*c[1]*c[2]*c[15]+(z^1)^6*c[1]*c[3]*c[15], c[4]^2*c[11]-(z^1)^3*c[1]*c[6]*c[11]-(z^1)^3*c[3]*c[4]*c[12]+(z^1)^7*c[1]*c[7]*c[12], c[3]*c[6]*c[7]+(z^1)^7*c[4]*c[6]*c[7]-(z^1)^3*c[2]*c[7]^2+(z^1)^2*c[3]*c[7]^2+(z^1)*c[2]^2*c[8]-2*c[2]*c[3]*c[8]-2*(z^1)^7*c[2]*c[4]*c[8]+2*(z^1)^6*c[3]*c[4]*c[8]-(z^1)^5*c[4]^2*c[8]+(z^1)*c[1]*c[5]*c[8]+c[1]*c[6]*c[8]-2*(z^1)^2*c[1]*c[7]*c[8], c[2]*c[6]*c[7]-c[4]*c[7]^2+(z^1)^7*c[2]*c[3]*c[8]-(z^1)^6*c[2]*c[4]*c[8]+(z^1)^5*c[3]*c[4]*c[8]-(z^1)^4*c[4]^2*c[8]+c[1]*c[5]*c[8]-(z^1)*c[1]*c[7]*c[8], c[3]*c[6]^2+(z^1)^7*c[4]*c[6]^2+(z^1)*c[4]*c[6]*c[7]+(z^1)^5*c[2]*c[7]^2-(z^1)^4*c[3]*c[7]^2-(z^1)^3*c[4]*c[7]^2-(z^1)^3*c[2]^2*c[8]+2*(z^1)^2*c[2]*c[3]*c[8]-2*(z^1)*c[2]*c[4]*c[8]-(z^1)^7*c[4]^2*c[8]-(z^1)^3*c[1]*c[5]*c[8]-2*(z^1)^2*c[1]*c[6]*c[8]+3*(z^1)^4*c[1]*c[7]*c[8], c[2]*c[6]^2-c[4]*c[6]*c[7]-c[2]*c[4]*c[8]-(z^1)^6*c[4]^2*c[8]-(z^1)*c[1]*c[6]*c[8]+(z^1)^3*c[1]*c[7]*c[8], c[2]*c[4]*c[6]-(z^1)^6*c[4]^2*c[6]-(z^1)*c[1]*c[6]^2-(z^1)*c[3]*c[4]*c[7]-c[4]^2*c[7]+(z^1)^5*c[1]*c[7]^2-(z^1)^3*c[1]*c[2]*c[8]+(z^1)^2*c[1]*c[3]*c[8], c[2]*c[3]*c[6]-(z^1)^6*c[3]*c[4]*c[6]-c[1]*c[6]^2-(z^1)*c[2]*c[4]*c[7]-c[3]*c[4]*c[7]+(z^1)^4*c[1]*c[7]^2-(z^1)*c[1]*c[3]*c[8]+c[1]*c[4]*c[8], c[2]^2*c[6]+(z^1)^4*c[4]^2*c[6]-(z^1)^7*c[1]*c[6]^2-(z^1)*c[2]*c[3]*c[7]-c[2]*c[4]*c[7]-(z^1)^7*c[3]*c[4]*c[7]-(z^1)^6*c[4]^2*c[7]+(z^1)^2*c[1]*c[5]*c[7]-(z^1)*c[1]*c[6]*c[7]-(z^1)^3*c[1]*c[7]^2+(z^1)*c[1]*c[2]*c[8]-2*c[1]*c[3]*c[8]-(z^1)^7*c[1]*c[4]*c[8], c[8]*c[12]^3-(z^1)^7*c[5]*c[12]^2*c[15]-(z^1)^6*c[6]*c[12]^2*c[15]+c[7]*c[12]^2*c[15]-(z^1)^6*c[2]*c[12]*c[15]^2-(z^1)^5*c[3]*c[12]*c[15]^2-(z^1)^4*c[4]*c[12]*c[15]^2-(z^1)^5*c[1]*c[15]^3, c[8]^2*c[12]^2+2*c[7]*c[8]*c[12]*c[15]+(z^1)^6*c[5]^2*c[15]^2+(z^1)^4*c[6]^2*c[15]^2-c[7]^2*c[15]^2-2*(z^1)^6*c[2]*c[8]*c[15]^2-2*(z^1)^4*c[4]*c[8]*c[15]^2, c[7]*c[8]*c[12]^2-(z^1)^7*c[5]*c[7]*c[12]*c[15]-(z^1)^6*c[6]*c[7]*c[12]*c[15]+c[7]^2*c[12]*c[15]+(z^1)^4*c[4]*c[8]*c[12]*c[15]+(z^1)^4*c[2]*c[6]*c[15]^2+(z^1)^2*c[4]*c[6]*c[15]^2-(z^1)^5*c[3]*c[7]*c[15]^2-(z^1)^4*c[4]*c[7]*c[15]^2-(z^1)^5*c[1]*c[8]*c[15]^2, c[4]*c[8]*c[12]^2-(z^1)^6*c[4]*c[6]*c[12]*c[15]+(z^1)^2*c[2]*c[7]*c[12]*c[15]+c[4]*c[7]*c[12]*c[15]-(z^1)*c[1]*c[8]*c[12]*c[15]-c[1]*c[5]*c[15]^2+2*(z^1)*c[1]*c[7]*c[15]^2, c[1]*c[8]*c[12]^2-(z^1)^5*c[2]*c[4]*c[12]*c[15]-(z^1)^4*c[3]*c[4]*c[12]*c[15]-(z^1)^3*c[4]^2*c[12]*c[15]-(z^1)^7*c[1]*c[5]*c[12]*c[15]+(z^1)^6*c[1]*c[6]*c[12]*c[15]-c[1]*c[7]*c[12]*c[15]-(z^1)^4*c[1]*c[4]*c[15]^2, c[2]*c[4]*c[12]^2-(z^1)^7*c[3]*c[4]*c[12]^2-(z^1)^6*c[4]^2*c[12]^2-2*(z^1)*c[1]*c[6]*c[12]^2-2*(z^1)^3*c[1]*c[7]*c[12]^2-(z^1)*c[1]*c[2]*c[12]*c[15]-c[1]*c[3]*c[12]*c[15]-c[1]^2*c[15]^2, c[7]^2*c[8]*c[12]+(z^1)^4*c[4]*c[8]^2*c[12]-(z^1)^7*c[5]*c[7]^2*c[15]-(z^1)^6*c[6]*c[7]^2*c[15]+c[7]^3*c[15]+(z^1)^4*c[2]*c[6]*c[8]*c[15]+(z^1)^2*c[4]*c[6]*c[8]*c[15]+2*(z^1)^6*c[2]*c[7]*c[8]*c[15]-(z^1)^5*c[3]*c[7]*c[8]*c[15]+(z^1)^4*c[4]*c[7]*c[8]*c[15]-(z^1)^5*c[1]*c[8]^2*c[15], c[4]*c[7]*c[8]*c[12]-(z^1)*c[1]*c[8]^2*c[12]-(z^1)^6*c[4]*c[6]*c[7]*c[15]+(z^1)^2*c[2]*c[7]^2*c[15]+c[4]*c[7]^2*c[15]-c[2]^2*c[8]*c[15]-(z^1)^7*c[2]*c[3]*c[8]*c[15]+3*(z^1)^6*c[2]*c[4]*c[8]*c[15]-(z^1)^5*c[3]*c[4]*c[8]*c[15]+2*(z^1)^4*c[4]^2*c[8]*c[15]-c[1]*c[5]*c[8]*c[15]+2*(z^1)*c[1]*c[7]*c[8]*c[15], c[4]^2*c[8]*c[12]-(z^1)^5*c[1]*c[7]*c[8]*c[12]+(z^1)*c[1]*c[6]^2*c[15]-(z^1)^4*c[1]*c[5]*c[7]*c[15]+(z^1)^3*c[1]*c[6]*c[7]*c[15]+(z^1)^3*c[1]*c[2]*c[8]*c[15]-(z^1)^2*c[1]*c[3]*c[8]*c[15]-(z^1)*c[1]*c[4]*c[8]*c[15], c[2]*c[4]*c[7]*c[12]-(z^1)^7*c[3]*c[4]*c[7]*c[12]-(z^1)^6*c[4]^2*c[7]*c[12]-2*(z^1)*c[1]*c[6]*c[7]*c[12]-2*(z^1)^3*c[1]*c[7]^2*c[12]-(z^1)^7*c[1]*c[4]*c[8]*c[12]-(z^1)^7*c[1]*c[2]*c[6]*c[15]-(z^1)^5*c[1]*c[4]*c[6]*c[15]-c[1]*c[3]*c[7]*c[15]-c[1]^2*c[8]*c[15], c[4]^2*c[6]*c[12]-(z^1)^3*c[1]*c[6]^2*c[12]-(z^1)^3*c[3]*c[4]*c[7]*c[12]+(z^1)^7*c[1]*c[7]^2*c[12]-(z^1)^2*c[1]*c[3]*c[6]*c[15]+(z^1)^3*c[1]*c[4]*c[7]*c[15], c[2]*c[4]^2*c[12]-(z^1)^7*c[3]*c[4]^2*c[12]-(z^1)^6*c[4]^3*c[12]-2*(z^1)*c[1]*c[4]*c[6]*c[12]-2*(z^1)^3*c[1]*c[4]*c[7]*c[12]+(z^1)^4*c[1]^2*c[8]*c[12]-(z^1)^7*c[1]*c[4]^2*c[15]+(z^1)^3*c[1]^2*c[5]*c[15]-(z^1)^2*c[1]^2*c[6]*c[15]-(z^1)^4*c[1]^2*c[7]*c[15], c[2]*c[4]*c[7]^2-(z^1)^7*c[3]*c[4]*c[7]^2-(z^1)^6*c[4]^2*c[7]^2-2*(z^1)*c[1]*c[6]*c[7]^2-2*(z^1)^3*c[1]*c[7]^3+(z^1)^6*c[2]^2*c[4]*c[8]+2*(z^1)^4*c[2]*c[4]^2*c[8]+(z^1)^2*c[4]^3*c[8]-(z^1)^7*c[1]*c[2]*c[6]*c[8]-(z^1)^5*c[1]*c[4]*c[6]*c[8]+2*(z^1)*c[1]*c[2]*c[7]*c[8]-c[1]*c[3]*c[7]*c[8]-3*(z^1)^7*c[1]*c[4]*c[7]*c[8]-c[1]^2*c[8]^2, c[2]*c[3]*c[7]^2+(z^1)^5*c[4]^2*c[7]^2-(z^1)*c[1]*c[5]*c[7]^2+c[1]*c[6]*c[7]^2+(z^1)^6*c[2]^2*c[3]*c[8]-(z^1)^5*c[2]^2*c[4]*c[8]+2*(z^1)^4*c[2]*c[3]*c[4]*c[8]-2*(z^1)^3*c[2]*c[4]^2*c[8]+(z^1)^2*c[3]*c[4]^2*c[8]-(z^1)*c[4]^3*c[8]-(z^1)^6*c[1]*c[3]*c[5]*c[8]+(z^1)^6*c[1]*c[2]*c[6]*c[8]-2*(z^1)^7*c[1]*c[3]*c[7]*c[8]+2*(z^1)^6*c[1]*c[4]*c[7]*c[8], c[2]^2*c[7]^2+(z^1)^5*c[3]*c[4]*c[7]^2-c[1]*c[5]*c[7]^2-(z^1)^7*c[1]*c[6]*c[7]^2+(z^1)^6*c[2]^3*c[8]-(z^1)^5*c[2]^2*c[3]*c[8]+2*(z^1)^4*c[2]^2*c[4]*c[8]-2*(z^1)^3*c[2]*c[3]*c[4]*c[8]+(z^1)^2*c[2]*c[4]^2*c[8]-(z^1)*c[3]*c[4]^2*c[8]+(z^1)^5*c[1]*c[2]*c[6]*c[8]+(z^1)^3*c[1]*c[4]*c[6]*c[8]-2*(z^1)^7*c[1]*c[2]*c[7]*c[8]+(z^1)^6*c[1]*c[3]*c[7]*c[8]-(z^1)^5*c[1]*c[4]*c[7]*c[8], c[4]^2*c[6]*c[7]-(z^1)^3*c[1]*c[6]^2*c[7]-(z^1)^3*c[3]*c[4]*c[7]^2+(z^1)^7*c[1]*c[7]^3+(z^1)*c[2]*c[3]*c[4]*c[8]-c[2]*c[4]^2*c[8]-(z^1)^7*c[3]*c[4]^2*c[8]+(z^1)^6*c[4]^3*c[8]+(z^1)^3*c[1]*c[2]*c[6]*c[8]-(z^1)^2*c[1]*c[3]*c[6]*c[8]+(z^1)*c[1]*c[4]*c[6]*c[8]-(z^1)^5*c[1]*c[2]*c[7]*c[8], c[4]^2*c[6]^2-(z^1)^3*c[1]*c[6]^3-(z^1)^5*c[1]*c[6]^2*c[7]+(z^1)^5*c[3]*c[4]*c[7]^2+(z^1)^4*c[4]^2*c[7]^2-(z^1)^7*c[1]*c[6]*c[7]^2+(z^1)*c[1]*c[7]^3-(z^1)^3*c[2]*c[3]*c[4]*c[8]-(z^1)*c[3]*c[4]^2*c[8]-2*c[4]^3*c[8]+(z^1)^4*c[1]*c[3]*c[6]*c[8]+3*(z^1)^3*c[1]*c[4]*c[6]*c[8]+(z^1)^7*c[1]*c[2]*c[7]*c[8]+(z^1)^5*c[1]*c[4]*c[7]*c[8]-(z^1)^6*c[1]^2*c[8]^2 ];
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
U := [3,4,12,14,15];  // final1122 item 3: forced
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
GBQ := Gens;  // final1122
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
// ---- target stratum 91
StratumB := 91; NB := 2; EB := [1, 0, 0, 0]; PB := [[1, 1, -3, 1]];
NCB := 14; WordsB := [[3, 4, 4, 4],[2, 3, 4, 4],[2, 4, 3, 4],[2, 4, 4, 3],[2, 2, 3, 4],[2, 2, 4, 3],[2, 3, 2, 4],[2, 2, 2, 3],[1, 1, 3, 4],[1, 1, 4, 3],[1, 3, 1, 4],[1, 1, 2, 3],[1, 1, 3, 2],[1, 2, 1, 3]];
mB0 := #PB;
if mB0 gt 0 then FB := RationalFunctionField(K, mB0); else FB := K; end if;
sB1 := mB0 ge 1 select FB.1 else FB!1; sB2 := mB0 ge 2 select FB.2 else FB!1; sB3 := mB0 ge 3 select FB.3 else FB!1;
RB<[cB]> := PolynomialRing(FB, NCB);
zB := z^8;
OthersB := [*
  <"st091_2211_1", "CANDIDATE", [ RB | cB[2] + -1/sB1^2*cB[4], cB[3] + -1/sB1*cB[4], cB[5] + -sB1*cB[7], cB[6] + -sB1^2*cB[7], cB[9] + sB1*cB[11], cB[10] + sB1^2*cB[11], cB[12] + -1*cB[14], cB[13] + -1/sB1*cB[14] ]>,
  <"st091_2211_10", "CANDIDATE", [ RB | cB[1]^2*cB[7]*cB[14] + -1*cB[1]^2*cB[8]*cB[11] + 4*cB[1]*cB[3]*cB[7]*cB[11] + -1/sB1^5*cB[1]*cB[4]^2*cB[14] + -4/sB1^3*cB[1]*cB[4]*cB[7]*cB[10] + 4/sB1*cB[1]*cB[4]*cB[7]*cB[11] + 1/sB1^5*cB[2]*cB[3]*cB[4]*cB[10] + 3/sB1^6*cB[2]*cB[4]^2*cB[10] + -1/sB1^5*cB[3]^3*cB[10] + -3/sB1^6*cB[3]^2*cB[4]*cB[10] + -3/sB1^4*cB[3]^2*cB[4]*cB[11] + 2/sB1^7*cB[3]*cB[4]^2*cB[10] + -3/sB1^5*cB[3]*cB[4]^2*cB[11] + 2/sB1^8*cB[4]^3*cB[10] + -1/sB1^6*cB[4]^3*cB[11], cB[1]^2*cB[8]^2 + -6/sB1*cB[1]*cB[4]*cB[7]*cB[8] + 12*sB1*cB[1]*cB[6]*cB[7]^2 + -8*sB1^3*cB[1]*cB[7]^3 + 8*cB[2]*cB[4]*cB[7]^2 + -1/sB1^4*cB[3]^2*cB[6]^2 + -4/sB1^2*cB[3]^2*cB[6]*cB[7] + -8*cB[3]^2*cB[7]^2 + 12/sB1^5*cB[3]*cB[4]^2*cB[8] + 4/sB1^4*cB[3]*cB[4]*cB[5]*cB[6] + -14/sB1^5*cB[3]*cB[4]*cB[6]^2 + 4/sB1^3*cB[3]*cB[4]*cB[6]*cB[7] + 4/sB1*cB[3]*cB[4]*cB[7]^2 + -8/sB1^6*cB[4]^3*cB[8] + 8/sB1^4*cB[4]^2*cB[5]^2 + 8/sB1^5*cB[4]^2*cB[5]*cB[6] + -20/sB1^3*cB[4]^2*cB[5]*cB[7] + 15/sB1^6*cB[4]^2*cB[6]^2 + -16/sB1^4*cB[4]^2*cB[6]*cB[7] + 9/sB1^2*cB[4]^2*cB[7]^2, cB[1]^2*cB[8]*cB[14] + -1/sB1*cB[1]*cB[4]*cB[7]*cB[14] + -1/sB1*cB[1]*cB[4]*cB[8]*cB[11] + -4*sB1*cB[1]*cB[7]^2*cB[10] + 8*sB1^3*cB[1]*cB[7]^2*cB[11] + 4/sB1^2*cB[2]*cB[4]*cB[7]*cB[10] + -4/sB1^2*cB[3]^2*cB[7]*cB[10] + -1*cB[3]^2*cB[7]*cB[11] + -1/sB1^4*cB[3]*cB[4]*cB[6]*cB[9] + -5/sB1*cB[3]*cB[4]*cB[7]*cB[11] + 1/sB1^4*cB[4]^2*cB[5]*cB[9] + 4/sB1^4*cB[4]^2*cB[7]*cB[10] + -1/sB1^2*cB[4]^2*cB[7]*cB[11], cB[1]^2*cB[14]^2 + 2/sB1*cB[1]*cB[4]*cB[11]*cB[14] + 4*sB1*cB[1]*cB[7]*cB[10]*cB[11] + -1/sB1^4*cB[3]^2*cB[10]^2 + -2/sB1^5*cB[3]*cB[4]*cB[10]^2 + -4/sB1^3*cB[3]*cB[4]*cB[10]*cB[11] + 3/sB1^6*cB[4]^2*cB[10]^2 + 1/sB1^2*cB[4]^2*cB[11]^2, cB[1]*cB[2]*cB[7] + 1/sB1^3*cB[1]*cB[3]*cB[6] + -3/sB1*cB[1]*cB[3]*cB[7] + -1/sB1^4*cB[1]*cB[4]*cB[6] + 2/sB1^2*cB[1]*cB[4]*cB[7] + -1/sB1^3*cB[2]^2*cB[4] + 1/sB1^3*cB[2]*cB[3]^2 + 1/sB1^4*cB[2]*cB[3]*cB[4] + -1/sB1^5*cB[2]*cB[4]^2 + -1/sB1^4*cB[3]^3 + 1/sB1^5*cB[3]^2*cB[4], cB[1]*cB[3]*cB[8] + -1/sB1*cB[1]*cB[4]*cB[8] + 2*sB1*cB[1]*cB[6]*cB[7] + -2*sB1^3*cB[1]*cB[7]^2 + 2*cB[2]*cB[4]*cB[7] + -1/sB1^2*cB[3]^2*cB[6] + -2*cB[3]^2*cB[7] + 2/sB1^2*cB[3]*cB[4]*cB[5] + -1/sB1*cB[3]*cB[4]*cB[7] + 1/sB1^4*cB[4]^2*cB[6] + -1/sB1^2*cB[4]^2*cB[7], cB[1]*cB[4]*cB[8]^2*cB[11] + -sB1^4*cB[1]*cB[7]^3*cB[14] + sB1^4*cB[1]*cB[7]^2*cB[8]*cB[11] + -sB1^3*cB[3]*cB[7]^3*cB[9] + -sB1^2*cB[3]*cB[7]^3*cB[10] + -2*sB1^4*cB[3]*cB[7]^3*cB[11] + 4/sB1^5*cB[4]^3*cB[8]*cB[14] + -2/sB1^5*cB[4]^2*cB[6]^2*cB[14] + 1/sB1^2*cB[4]^2*cB[6]*cB[7]*cB[13] + -1/sB1^3*cB[4]^2*cB[6]*cB[7]*cB[14] + 3/sB1^5*cB[4]^2*cB[6]*cB[8]*cB[10] + -7/sB1^3*cB[4]^2*cB[6]*cB[8]*cB[11] + -1*cB[4]^2*cB[7]^2*cB[13] + 2/sB1^3*cB[4]^2*cB[7]*cB[8]*cB[10] + sB1*cB[4]*cB[5]*cB[7]^2*cB[9] + 1/sB1^4*cB[4]*cB[6]^3*cB[9] + 3/sB1^3*cB[4]*cB[6]^3*cB[11] + -1/sB1^2*cB[4]*cB[6]^2*cB[7]*cB[9] + -3/sB1^3*cB[4]*cB[6]^2*cB[7]*cB[10] + 1/sB1*cB[4]*cB[6]^2*cB[7]*cB[11] + -1*cB[4]*cB[6]*cB[7]^2*cB[9] + -2/sB1*cB[4]*cB[6]*cB[7]^2*cB[10] + sB1*cB[4]*cB[6]*cB[7]^2*cB[11] + sB1^2*cB[4]*cB[7]^3*cB[9] + sB1*cB[4]*cB[7]^3*cB[10] + 2*sB1^3*cB[4]*cB[7]^3*cB[11], cB[1]*cB[4]*cB[8]*cB[14] + -sB1^4*cB[1]*cB[7]^2*cB[14] + sB1^4*cB[1]*cB[7]*cB[8]*cB[11] + -sB1^3*cB[3]*cB[7]^2*cB[9] + -sB1^2*cB[3]*cB[7]^2*cB[10] + -2*sB1^4*cB[3]*cB[7]^2*cB[11] + 1/sB1^3*cB[4]^2*cB[8]*cB[10] + -2/sB1*cB[4]^2*cB[8]*cB[11] + sB1*cB[4]*cB[5]*cB[7]*cB[9] + 1/sB1*cB[4]*cB[6]^2*cB[11] + -1*cB[4]*cB[6]*cB[7]*cB[9] + -1/sB1*cB[4]*cB[6]*cB[7]*cB[10] + sB1^2*cB[4]*cB[7]^2*cB[9] + sB1*cB[4]*cB[7]^2*cB[10] + 2*sB1^3*cB[4]*cB[7]^2*cB[11], cB[1]*cB[4]*cB[14]^2 + -sB1^4*cB[1]*cB[7]*cB[11]*cB[14] + sB1^4*cB[1]*cB[8]*cB[11]^2 + -sB1^3*cB[3]*cB[7]*cB[9]*cB[11] + -sB1^2*cB[3]*cB[7]*cB[10]*cB[11] + -2*sB1^4*cB[3]*cB[7]*cB[11]^2 + -1/sB1^3*cB[4]^2*cB[10]*cB[12] + -1/sB1*cB[4]^2*cB[11]*cB[12] + 1/sB1*cB[4]^2*cB[11]*cB[14] + -1/sB1*cB[4]*cB[6]*cB[9]^2 + -1*cB[4]*cB[6]*cB[9]*cB[11] + -1/sB1*cB[4]*cB[6]*cB[10]*cB[11] + -2*sB1*cB[4]*cB[6]*cB[11]^2 + sB1*cB[4]*cB[7]*cB[9]^2 + 2*sB1^2*cB[4]*cB[7]*cB[9]*cB[11] + 1/sB1*cB[4]*cB[7]*cB[10]^2 + 3*sB1*cB[4]*cB[7]*cB[10]*cB[11] + 2*sB1^3*cB[4]*cB[7]*cB[11]^2, cB[1]*cB[5] + 1/sB1*cB[1]*cB[6] + -2*sB1*cB[1]*cB[7] + 1/sB1^2*cB[2]*cB[4] + -1/sB1^2*cB[3]^2, cB[1]*cB[6]^2 + -2*sB1^2*cB[1]*cB[6]*cB[7] + sB1^4*cB[1]*cB[7]^2 + -sB1*cB[2]*cB[4]*cB[7] + sB1*cB[3]^2*cB[7] + -1/sB1*cB[3]*cB[4]*cB[5] + cB[3]*cB[4]*cB[7] + -1/sB1^3*cB[4]^2*cB[6] + 1/sB1*cB[4]^2*cB[7], cB[1]*cB[6]*cB[8] + -sB1^2*cB[1]*cB[7]*cB[8] + 2/sB1^2*cB[3]*cB[4]*cB[8] + -1/sB1^2*cB[3]*cB[6]^2 + -1*cB[3]*cB[6]*cB[7] + -2/sB1^3*cB[4]^2*cB[8] + 1/sB1^3*cB[4]*cB[6]^2 + sB1*cB[4]*cB[7]^2, cB[1]*cB[6]*cB[9] + 2*sB1*cB[1]*cB[7]*cB[10] + -3*sB1^3*cB[1]*cB[7]*cB[11] + -2/sB1^2*cB[2]*cB[4]*cB[10] + 2/sB1^2*cB[3]^2*cB[10] + cB[3]^2*cB[11] + -1/sB1^2*cB[3]*cB[4]*cB[9] + -1/sB1^3*cB[3]*cB[4]*cB[10] + 1/sB1*cB[3]*cB[4]*cB[11] + -1/sB1^4*cB[4]^2*cB[10] + 1/sB1^2*cB[4]^2*cB[11], cB[1]*cB[6]*cB[10] + -sB1^4*cB[1]*cB[7]*cB[11] + cB[3]*cB[4]*cB[11] + -1/sB1^3*cB[4]^2*cB[10], cB[1]*cB[6]*cB[11] + cB[1]*cB[7]*cB[10] + -2*sB1^2*cB[1]*cB[7]*cB[11] + -1/sB1^3*cB[2]*cB[4]*cB[10] + 1/sB1^3*cB[3]^2*cB[10] + 1/sB1^2*cB[3]*cB[4]*cB[11] + -1/sB1^5*cB[4]^2*cB[10], cB[1]*cB[6]*cB[14] + -sB1^2*cB[1]*cB[7]*cB[14] + -1*cB[3]*cB[7]*cB[10] + -sB1^2*cB[3]*cB[7]*cB[11] + -1/sB1^2*cB[4]*cB[6]*cB[9] + cB[4]*cB[7]*cB[9] + 1/sB1*cB[4]*cB[7]*cB[10] + sB1*cB[4]*cB[7]*cB[11], cB[1]*cB[7]*cB[8]*cB[14] + -1*cB[1]*cB[8]^2*cB[11] + -4/sB1^5*cB[4]^2*cB[8]*cB[14] + 2/sB1^5*cB[4]*cB[6]^2*cB[14] + -1/sB1^2*cB[4]*cB[6]*cB[7]*cB[13] + 1/sB1^3*cB[4]*cB[6]*cB[7]*cB[14] + -3/sB1^5*cB[4]*cB[6]*cB[8]*cB[10] + 7/sB1^3*cB[4]*cB[6]*cB[8]*cB[11] + cB[4]*cB[7]^2*cB[13] + -1/sB1^3*cB[4]*cB[7]*cB[8]*cB[10] + -2/sB1*cB[4]*cB[7]*cB[8]*cB[11] + -1/sB1^4*cB[6]^3*cB[9] + -3/sB1^3*cB[6]^3*cB[11] + 1/sB1^2*cB[6]^2*cB[7]*cB[9] + 3/sB1^3*cB[6]^2*cB[7]*cB[10] + 1/sB1*cB[6]*cB[7]^2*cB[10] + -sB1*cB[6]*cB[7]^2*cB[11], cB[1]*cB[7]*cB[9] + 1/sB1*cB[1]*cB[7]*cB[10] + -2*sB1*cB[1]*cB[7]*cB[11] + -1/sB1^4*cB[2]*cB[4]*cB[10] + 1/sB1^4*cB[3]^2*cB[10] + -1/sB1^4*cB[3]*cB[4]*cB[9] + 1/sB1^3*cB[3]*cB[4]*cB[11] + -1/sB1^6*cB[4]^2*cB[10] + 1/sB1^4*cB[4]^2*cB[11], cB[1]*cB[7]*cB[10]^2 + -2*sB1^2*cB[1]*cB[7]*cB[10]*cB[11] + sB1^4*cB[1]*cB[7]*cB[11]^2 + -1/sB1^3*cB[2]*cB[4]*cB[10]^2 + 1/sB1^3*cB[3]^2*cB[10]^2 + 1/sB1^2*cB[3]*cB[4]*cB[10]*cB[11] + -1*cB[3]*cB[4]*cB[11]^2 + -1/sB1^5*cB[4]^2*cB[10]^2 + 1/sB1^3*cB[4]^2*cB[10]*cB[11], cB[1]*cB[7]*cB[14]^2 + -1*cB[1]*cB[8]*cB[11]*cB[14] + -1/sB1^3*cB[4]*cB[7]*cB[10]*cB[12] + -1/sB1*cB[4]*cB[7]*cB[11]*cB[12] + 1/sB1*cB[4]*cB[7]*cB[11]*cB[14] + -1/sB1^3*cB[4]*cB[8]*cB[10]*cB[11] + 2/sB1*cB[4]*cB[8]*cB[11]^2 + -1/sB1*cB[6]^2*cB[11]^2 + -2*sB1*cB[6]*cB[7]*cB[11]^2 + 1/sB1*cB[7]^2*cB[10]^2 + 2*sB1*cB[7]^2*cB[10]*cB[11], cB[1]*cB[8]^3*cB[11] + 4/sB1^5*cB[4]^2*cB[8]^2*cB[14] + 4/sB1^5*cB[4]*cB[6]*cB[8]^2*cB[10] + -8/sB1^3*cB[4]*cB[6]*cB[8]^2*cB[11] + -7/sB1*cB[4]*cB[7]^2*cB[8]*cB[14] + 4/sB1^3*cB[4]*cB[7]*cB[8]^2*cB[10] + -2/sB1*cB[4]*cB[7]*cB[8]^2*cB[11] + -1/sB1^5*cB[6]^4*cB[14] + 1/sB1^2*cB[6]^3*cB[7]*cB[13] + -1/sB1^3*cB[6]^3*cB[7]*cB[14] + 1/sB1^4*cB[6]^3*cB[8]*cB[9] + 3/sB1^3*cB[6]^3*cB[8]*cB[11] + -1/2*cB[6]^2*cB[7]^2*cB[13] + 7/2/sB1*cB[6]^2*cB[7]^2*cB[14] + -1/sB1^2*cB[6]^2*cB[7]*cB[8]*cB[9] + -4/sB1^3*cB[6]^2*cB[7]*cB[8]*cB[10] + 3/sB1*cB[6]^2*cB[7]*cB[8]*cB[11] + -2*sB1^2*cB[6]*cB[7]^3*cB[13] + 3/2*sB1*cB[6]*cB[7]^3*cB[14] + -4/sB1*cB[6]*cB[7]^2*cB[8]*cB[10] + 9/2*sB1*cB[6]*cB[7]^2*cB[8]*cB[11] + 3/2*sB1^4*cB[7]^4*cB[13] + -3/2*sB1^3*cB[7]^3*cB[8]*cB[11], cB[1]*cB[8]^2*cB[14] + -4/sB1*cB[4]*cB[7]*cB[8]*cB[14] + 1/sB1^3*cB[4]*cB[8]^2*cB[10] + -2/sB1*cB[4]*cB[8]^2*cB[11] + 2/sB1*cB[6]^2*cB[7]*cB[14] + 1/sB1*cB[6]^2*cB[8]*cB[11] + -sB1^2*cB[6]*cB[7]^2*cB[13] + sB1*cB[6]*cB[7]^2*cB[14] + -1/sB1*cB[6]*cB[7]*cB[8]*cB[10] + 2*sB1*cB[6]*cB[7]*cB[8]*cB[11] + sB1^4*cB[7]^3*cB[13] + -sB1^3*cB[7]^2*cB[8]*cB[11], cB[1]*cB[8]*cB[9] + -sB1*cB[1]*cB[8]*cB[11] + -1/sB1^2*cB[3]*cB[6]*cB[9] + -1*cB[3]*cB[7]*cB[9] + 1/sB1^2*cB[4]*cB[5]*cB[9] + cB[4]*cB[7]*cB[11], cB[1]*cB[8]*cB[10] + -sB1^2*cB[1]*cB[8]*cB[11] + sB1*cB[3]*cB[7]*cB[9] + sB1^2*cB[3]*cB[7]*cB[11] + -1/sB1*cB[4]*cB[5]*cB[9] + 1/sB1*cB[4]*cB[6]*cB[11] + -1/sB1*cB[4]*cB[7]*cB[10] + -sB1*cB[4]*cB[7]*cB[11], cB[1]*cB[8]*cB[14]^2 + -1/sB1*cB[4]*cB[8]*cB[11]*cB[14] + 1/2*cB[6]^2*cB[11]*cB[13] + 1/2/sB1*cB[6]^2*cB[11]*cB[14] + 3/2*sB1*cB[6]*cB[7]*cB[11]*cB[14] + 1/2*sB1*cB[6]*cB[8]*cB[11]^2 + -1/2*sB1^4*cB[7]^2*cB[11]*cB[13] + sB1^3*cB[7]^2*cB[11]*cB[14] + 1/2*sB1^3*cB[7]*cB[8]*cB[11]^2, cB[1]*cB[12] + cB[1]*cB[14] + -1/sB1*cB[2]*cB[10] + 1/sB1*cB[4]*cB[11], cB[1]*cB[13] + 1/sB1*cB[1]*cB[14] + 1/sB1^3*cB[3]*cB[10] + 1/sB1*cB[3]*cB[11] + -1/sB1^3*cB[4]*cB[9] + -1/sB1^4*cB[4]*cB[10], cB[1]*cB[14]^3 + 1/sB1*cB[4]*cB[11]*cB[12]^2 + -1/sB1*cB[4]*cB[11]*cB[12]*cB[14] + 1/sB1*cB[4]*cB[11]*cB[14]^2 + -sB1*cB[6]*cB[11]^2*cB[14] + -sB1*cB[7]*cB[10]*cB[11]*cB[12] + -2*sB1^3*cB[7]*cB[11]^2*cB[12] + sB1^3*cB[7]*cB[11]^2*cB[14] + sB1*cB[8]*cB[10]*cB[11]^2, cB[2]*cB[4]*cB[12] + -sB1^2*cB[2]*cB[7]*cB[10] + -1*cB[3]^2*cB[12] + sB1*cB[3]*cB[7]*cB[10] + sB1^3*cB[3]*cB[7]*cB[11] + 1/sB1*cB[4]*cB[6]*cB[9] + -1*cB[4]*cB[6]*cB[11] + -sB1*cB[4]*cB[7]*cB[9], cB[2]*cB[5] + -sB1*cB[2]*cB[7] + -1/sB1*cB[3]*cB[5] + 1/sB1^2*cB[3]*cB[6] + -1/sB1^3*cB[4]*cB[6] + 1/sB1*cB[4]*cB[7], cB[2]*cB[6] + -1/sB1*cB[3]*cB[6] + -sB1*cB[3]*cB[7] + 1/sB1*cB[4]*cB[5] + 1/sB1^2*cB[4]*cB[6] + -1*cB[4]*cB[7], cB[2]*cB[8] + -2/sB1*cB[3]*cB[8] + 1/sB1^2*cB[4]*cB[8] + 1/sB1*cB[5]*cB[6] + -sB1^2*cB[7]^2, cB[2]*cB[9] + -1/sB1*cB[3]*cB[9] + -1*cB[3]*cB[11] + 1/sB1*cB[4]*cB[11], cB[2]*cB[11] + -1/sB1^3*cB[3]*cB[10] + -1/sB1*cB[3]*cB[11] + 1/sB1^4*cB[4]*cB[10], cB[2]*cB[13] + -1/sB1^3*cB[4]*cB[12] + -1/sB1^2*cB[6]*cB[9] + -1/sB1*cB[6]*cB[11] + 1/sB1*cB[7]*cB[10] + sB1*cB[7]*cB[11], cB[2]*cB[14] + 1/sB1*cB[3]*cB[12] + cB[6]*cB[11] + -1*cB[7]*cB[10], cB[3]^2*cB[8] + -2/sB1*cB[3]*cB[4]*cB[8] + -1*cB[3]*cB[5]*cB[6] + 1/sB1*cB[3]*cB[6]^2 + 1/sB1^2*cB[4]^2*cB[8] + sB1*cB[4]*cB[5]*cB[7] + -1/sB1^2*cB[4]*cB[6]^2 + cB[4]*cB[6]*cB[7] + -sB1^2*cB[4]*cB[7]^2, cB[3]*cB[5]*cB[7] + 1/sB1^3*cB[3]*cB[6]^2 + -1/sB1*cB[3]*cB[6]*cB[7] + -sB1*cB[3]*cB[7]^2 + -1/sB1^2*cB[4]*cB[5]^2 + -1/sB1^3*cB[4]*cB[5]*cB[6] + 2/sB1*cB[4]*cB[5]*cB[7] + -1/sB1^4*cB[4]*cB[6]^2 + 2/sB1^2*cB[4]*cB[6]*cB[7] + -1*cB[4]*cB[7]^2, cB[3]*cB[5]*cB[8] + -sB1*cB[3]*cB[7]*cB[8] + -2/sB1*cB[4]*cB[5]*cB[8] + -1/sB1^2*cB[4]*cB[6]*cB[8] + 3*cB[4]*cB[7]*cB[8] + -1*cB[5]^2*cB[6] + 1/sB1*cB[5]*cB[6]^2 + sB1*cB[5]*cB[6]*cB[7] + sB1^3*cB[5]*cB[7]^2 + -sB1^2*cB[6]*cB[7]^2 + -sB1^4*cB[7]^3, cB[3]*cB[6]*cB[8] + -sB1^2*cB[3]*cB[7]*cB[8] + cB[4]*cB[5]*cB[8] + -sB1*cB[4]*cB[7]*cB[8] + -1*cB[5]*cB[6]^2 + sB1^3*cB[6]*cB[7]^2, cB[3]*cB[6]*cB[10] + -sB1^4*cB[3]*cB[7]*cB[11] + -1*cB[4]*cB[6]*cB[9] + -1/sB1*cB[4]*cB[6]*cB[10] + sB1*cB[4]*cB[6]*cB[11] + sB1^2*cB[4]*cB[7]*cB[9], cB[3]*cB[6]*cB[11] + -sB1*cB[3]*cB[7]*cB[9] + 1/sB1*cB[4]*cB[5]*cB[9] + 1/sB1^2*cB[4]*cB[6]*cB[9] + -1/sB1*cB[4]*cB[6]*cB[11] + -1*cB[4]*cB[7]*cB[9], cB[3]*cB[8]*cB[9] + 2/sB1^2*cB[4]*cB[8]*cB[10] + -3*cB[4]*cB[8]*cB[11] + -1*cB[5]*cB[6]*cB[9] + 1/sB1*cB[6]^2*cB[9] + 2*cB[6]^2*cB[11] + -2*sB1*cB[6]*cB[7]*cB[9] + -2*cB[6]*cB[7]*cB[10] + -sB1^2*cB[6]*cB[7]*cB[11] + sB1^3*cB[7]^2*cB[9] + 2*sB1^4*cB[7]^2*cB[11], cB[3]*cB[8]*cB[10] + -sB1*cB[4]*cB[8]*cB[11] + sB1*cB[6]^2*cB[11] + -sB1*cB[6]*cB[7]*cB[10], cB[3]*cB[8]*cB[11] + 1/sB1^3*cB[4]*cB[8]*cB[10] + -2/sB1*cB[4]*cB[8]*cB[11] + 1/sB1^2*cB[6]^2*cB[9] + 1/sB1*cB[6]^2*cB[11] + -1*cB[6]*cB[7]*cB[9] + -1/sB1*cB[6]*cB[7]*cB[10] + -sB1*cB[6]*cB[7]*cB[11] + sB1^3*cB[7]^2*cB[11], cB[3]*cB[8]*cB[12] + 1/sB1*cB[4]*cB[8]*cB[14] + -1/sB1*cB[6]^2*cB[14] + sB1^2*cB[6]*cB[7]*cB[13] + -sB1^4*cB[7]^2*cB[13] + sB1^3*cB[7]^2*cB[14] + -sB1*cB[7]*cB[8]*cB[10] + sB1^3*cB[7]*cB[8]*cB[11], cB[3]*cB[11]*cB[12] + -1/sB1^3*cB[4]*cB[10]*cB[12] + -1/sB1*cB[6]*cB[10]*cB[11] + 1/sB1*cB[7]*cB[10]^2, cB[3]*cB[13] + 1/sB1^2*cB[4]*cB[14] + -1/sB1*cB[6]*cB[9] + sB1^2*cB[7]*cB[11], cB[3]*cB[14] + 1/sB1*cB[4]*cB[12] + sB1*cB[6]*cB[11] + -sB1*cB[7]*cB[10], cB[4]*cB[5]^2*cB[8] + 2/sB1*cB[4]*cB[5]*cB[6]*cB[8] + -4*sB1*cB[4]*cB[5]*cB[7]*cB[8] + 1/sB1^2*cB[4]*cB[6]^2*cB[8] + -4*cB[4]*cB[6]*cB[7]*cB[8] + 4*sB1^2*cB[4]*cB[7]^2*cB[8] + -sB1^2*cB[5]^2*cB[6]*cB[7] + -1/sB1*cB[5]*cB[6]^3 + sB1*cB[5]*cB[6]^2*cB[7] + sB1^3*cB[5]*cB[6]*cB[7]^2 + sB1^5*cB[5]*cB[7]^3 + sB1^2*cB[6]^2*cB[7]^2 + -sB1^4*cB[6]*cB[7]^3 + -sB1^6*cB[7]^4, cB[4]*cB[6]*cB[8]*cB[14] + -sB1^2*cB[4]*cB[7]*cB[8]*cB[14] + 1/2*cB[4]*cB[8]^2*cB[10] + -1/2*sB1^2*cB[4]*cB[8]^2*cB[11] + -1/2*cB[6]^3*cB[14] + 1/4*sB1^3*cB[6]^2*cB[7]*cB[13] + 1/4*sB1^2*cB[6]^2*cB[7]*cB[14] + -1/2*sB1^5*cB[6]*cB[7]^2*cB[13] + 1/4*sB1^4*cB[6]*cB[7]^2*cB[14] + -1/2*sB1^2*cB[6]*cB[7]*cB[8]*cB[10] + 3/4*sB1^4*cB[6]*cB[7]*cB[8]*cB[11] + 1/4*sB1^7*cB[7]^3*cB[13] + -1/4*sB1^6*cB[7]^2*cB[8]*cB[11], cB[4]*cB[8]*cB[9] + 1/sB1*cB[4]*cB[8]*cB[10] + -2*sB1*cB[4]*cB[8]*cB[11] + sB1*cB[6]^2*cB[11] + -sB1^2*cB[6]*cB[7]*cB[9] + -sB1*cB[6]*cB[7]*cB[10] + sB1^5*cB[7]^2*cB[11], cB[4]*cB[8]*cB[10]^2 + -2*sB1^2*cB[4]*cB[8]*cB[10]*cB[11] + sB1^4*cB[4]*cB[8]*cB[11]^2 + sB1^2*cB[6]^2*cB[10]*cB[11] + -sB1^2*cB[6]*cB[7]*cB[10]^2 + -sB1^6*cB[6]*cB[7]*cB[11]^2 + sB1^6*cB[7]^2*cB[10]*cB[11], cB[4]*cB[8]*cB[12] + cB[4]*cB[8]*cB[14] + 1/2*sB1*cB[6]^2*cB[13] + -1/2*cB[6]^2*cB[14] + 1/2*sB1^2*cB[6]*cB[7]*cB[14] + 1/2*sB1^2*cB[6]*cB[8]*cB[11] + -1/2*sB1^5*cB[7]^2*cB[13] + -sB1^2*cB[7]*cB[8]*cB[10] + 1/2*sB1^4*cB[7]*cB[8]*cB[11], cB[4]*cB[8]*cB[13] + 1/sB1*cB[4]*cB[8]*cB[14] + -1/2*cB[6]^2*cB[13] + -1/2/sB1*cB[6]^2*cB[14] + -1/2*sB1*cB[6]*cB[7]*cB[14] + -1/2*sB1*cB[6]*cB[8]*cB[11] + -1/2*sB1^4*cB[7]^2*cB[13] + 1/2*sB1^3*cB[7]*cB[8]*cB[11], cB[4]*cB[8]*cB[14]^2 + -1/2*cB[6]^2*cB[14]^2 + 1/4*sB1^3*cB[6]*cB[7]*cB[13]*cB[14] + -1/4*sB1^2*cB[6]*cB[7]*cB[14]^2 + 1/4*sB1^3*cB[6]*cB[8]*cB[11]*cB[13] + -1/4*sB1^2*cB[6]*cB[8]*cB[11]*cB[14] + -1/4*sB1^5*cB[7]^2*cB[13]*cB[14] + -1/4*sB1^5*cB[7]*cB[8]*cB[11]*cB[13] + 3/4*sB1^4*cB[7]*cB[8]*cB[11]*cB[14] + 1/4*sB1^4*cB[8]^2*cB[11]^2, cB[5]*cB[10] + sB1*cB[6]*cB[11] + -sB1*cB[7]*cB[10] + -sB1^3*cB[7]*cB[11], cB[5]*cB[11] + 1/sB1^2*cB[6]*cB[9] + -1*cB[7]*cB[9] + -sB1*cB[7]*cB[11], cB[5]*cB[12] + -1/sB1*cB[6]*cB[14] + -sB1*cB[7]*cB[12] + sB1*cB[7]*cB[14], cB[5]*cB[13] + 1/sB1^2*cB[6]*cB[14] + -1/sB1*cB[8]*cB[9] + cB[8]*cB[11], cB[5]*cB[14] + -1*cB[6]*cB[13] + sB1^2*cB[7]*cB[13] + -sB1*cB[7]*cB[14], cB[6]*cB[9]*cB[13] + -1*cB[6]*cB[11]*cB[14] + -sB1^2*cB[7]*cB[9]*cB[13] + -sB1^3*cB[7]*cB[11]*cB[13] + sB1*cB[8]*cB[9]*cB[11] + -sB1^2*cB[8]*cB[11]^2, cB[6]*cB[12] + sB1*cB[6]*cB[13] + -sB1^3*cB[7]*cB[13] + sB1^2*cB[7]*cB[14] + -1*cB[8]*cB[10] + sB1^2*cB[8]*cB[11], cB[6]*cB[13]^2 + 1/sB1^2*cB[6]*cB[14]^2 + -sB1^2*cB[7]*cB[13]^2 + sB1*cB[7]*cB[13]*cB[14] + sB1*cB[8]*cB[11]*cB[13] + cB[8]*cB[11]*cB[14], cB[9]*cB[10] + -sB1^3*cB[11]^2, cB[9]*cB[12] + sB1*cB[11]*cB[14], cB[9]*cB[14] + sB1^2*cB[11]*cB[13], cB[10]*cB[13] + sB1*cB[11]*cB[14], cB[10]*cB[14] + sB1^2*cB[11]*cB[12], cB[12]*cB[13] + -1/sB1*cB[14]^2 ]>,
  <"st091_2211_11", "CANDIDATE", [ RB | cB[1]^2*cB[7]*cB[14] + -1*cB[1]^2*cB[8]*cB[11] + 4*cB[1]*cB[3]*cB[7]*cB[11] + -1/sB1^5*cB[1]*cB[4]^2*cB[14] + 4/sB1^3*cB[1]*cB[4]*cB[7]*cB[10] + 4/sB1*cB[1]*cB[4]*cB[7]*cB[11] + -1/sB1^5*cB[2]*cB[3]*cB[4]*cB[10] + -3/sB1^6*cB[2]*cB[4]^2*cB[10] + 1/sB1^5*cB[3]^3*cB[10] + 3/sB1^6*cB[3]^2*cB[4]*cB[10] + -3/sB1^4*cB[3]^2*cB[4]*cB[11] + -2/sB1^7*cB[3]*cB[4]^2*cB[10] + -3/sB1^5*cB[3]*cB[4]^2*cB[11] + -2/sB1^8*cB[4]^3*cB[10] + -1/sB1^6*cB[4]^3*cB[11], cB[1]^2*cB[8]^2 + -6/sB1*cB[1]*cB[4]*cB[7]*cB[8] + 12*sB1*cB[1]*cB[6]*cB[7]^2 + -8*sB1^3*cB[1]*cB[7]^3 + 8*cB[2]*cB[4]*cB[7]^2 + -1/sB1^4*cB[3]^2*cB[6]^2 + -4/sB1^2*cB[3]^2*cB[6]*cB[7] + -8*cB[3]^2*cB[7]^2 + 12/sB1^5*cB[3]*cB[4]^2*cB[8] + 4/sB1^4*cB[3]*cB[4]*cB[5]*cB[6] + -14/sB1^5*cB[3]*cB[4]*cB[6]^2 + 4/sB1^3*cB[3]*cB[4]*cB[6]*cB[7] + 4/sB1*cB[3]*cB[4]*cB[7]^2 + -8/sB1^6*cB[4]^3*cB[8] + 8/sB1^4*cB[4]^2*cB[5]^2 + 8/sB1^5*cB[4]^2*cB[5]*cB[6] + -20/sB1^3*cB[4]^2*cB[5]*cB[7] + 15/sB1^6*cB[4]^2*cB[6]^2 + -16/sB1^4*cB[4]^2*cB[6]*cB[7] + 9/sB1^2*cB[4]^2*cB[7]^2, cB[1]^2*cB[8]*cB[14] + -1/sB1*cB[1]*cB[4]*cB[7]*cB[14] + -1/sB1*cB[1]*cB[4]*cB[8]*cB[11] + 4*sB1*cB[1]*cB[7]^2*cB[10] + 8*sB1^3*cB[1]*cB[7]^2*cB[11] + -4/sB1^2*cB[2]*cB[4]*cB[7]*cB[10] + 4/sB1^2*cB[3]^2*cB[7]*cB[10] + -1*cB[3]^2*cB[7]*cB[11] + 1/sB1^4*cB[3]*cB[4]*cB[6]*cB[9] + -5/sB1*cB[3]*cB[4]*cB[7]*cB[11] + -1/sB1^4*cB[4]^2*cB[5]*cB[9] + -4/sB1^4*cB[4]^2*cB[7]*cB[10] + -1/sB1^2*cB[4]^2*cB[7]*cB[11], cB[1]^2*cB[14]^2 + 2/sB1*cB[1]*cB[4]*cB[11]*cB[14] + -4*sB1*cB[1]*cB[7]*cB[10]*cB[11] + -1/sB1^4*cB[3]^2*cB[10]^2 + -2/sB1^5*cB[3]*cB[4]*cB[10]^2 + 4/sB1^3*cB[3]*cB[4]*cB[10]*cB[11] + 3/sB1^6*cB[4]^2*cB[10]^2 + 1/sB1^2*cB[4]^2*cB[11]^2, cB[1]*cB[2]*cB[7] + 1/sB1^3*cB[1]*cB[3]*cB[6] + -3/sB1*cB[1]*cB[3]*cB[7] + -1/sB1^4*cB[1]*cB[4]*cB[6] + 2/sB1^2*cB[1]*cB[4]*cB[7] + -1/sB1^3*cB[2]^2*cB[4] + 1/sB1^3*cB[2]*cB[3]^2 + 1/sB1^4*cB[2]*cB[3]*cB[4] + -1/sB1^5*cB[2]*cB[4]^2 + -1/sB1^4*cB[3]^3 + 1/sB1^5*cB[3]^2*cB[4], cB[1]*cB[3]*cB[8] + -1/sB1*cB[1]*cB[4]*cB[8] + 2*sB1*cB[1]*cB[6]*cB[7] + -2*sB1^3*cB[1]*cB[7]^2 + 2*cB[2]*cB[4]*cB[7] + -1/sB1^2*cB[3]^2*cB[6] + -2*cB[3]^2*cB[7] + 2/sB1^2*cB[3]*cB[4]*cB[5] + -1/sB1*cB[3]*cB[4]*cB[7] + 1/sB1^4*cB[4]^2*cB[6] + -1/sB1^2*cB[4]^2*cB[7], cB[1]*cB[4]*cB[8]^2*cB[11] + -sB1^4*cB[1]*cB[7]^3*cB[14] + sB1^4*cB[1]*cB[7]^2*cB[8]*cB[11] + sB1^3*cB[3]*cB[7]^3*cB[9] + sB1^2*cB[3]*cB[7]^3*cB[10] + -2*sB1^4*cB[3]*cB[7]^3*cB[11] + 4/sB1^5*cB[4]^3*cB[8]*cB[14] + -2/sB1^5*cB[4]^2*cB[6]^2*cB[14] + -1/sB1^2*cB[4]^2*cB[6]*cB[7]*cB[13] + -1/sB1^3*cB[4]^2*cB[6]*cB[7]*cB[14] + -3/sB1^5*cB[4]^2*cB[6]*cB[8]*cB[10] + -7/sB1^3*cB[4]^2*cB[6]*cB[8]*cB[11] + cB[4]^2*cB[7]^2*cB[13] + -2/sB1^3*cB[4]^2*cB[7]*cB[8]*cB[10] + -sB1*cB[4]*cB[5]*cB[7]^2*cB[9] + -1/sB1^4*cB[4]*cB[6]^3*cB[9] + 3/sB1^3*cB[4]*cB[6]^3*cB[11] + 1/sB1^2*cB[4]*cB[6]^2*cB[7]*cB[9] + 3/sB1^3*cB[4]*cB[6]^2*cB[7]*cB[10] + 1/sB1*cB[4]*cB[6]^2*cB[7]*cB[11] + cB[4]*cB[6]*cB[7]^2*cB[9] + 2/sB1*cB[4]*cB[6]*cB[7]^2*cB[10] + sB1*cB[4]*cB[6]*cB[7]^2*cB[11] + -sB1^2*cB[4]*cB[7]^3*cB[9] + -sB1*cB[4]*cB[7]^3*cB[10] + 2*sB1^3*cB[4]*cB[7]^3*cB[11], cB[1]*cB[4]*cB[8]*cB[14] + -sB1^4*cB[1]*cB[7]^2*cB[14] + sB1^4*cB[1]*cB[7]*cB[8]*cB[11] + sB1^3*cB[3]*cB[7]^2*cB[9] + sB1^2*cB[3]*cB[7]^2*cB[10] + -2*sB1^4*cB[3]*cB[7]^2*cB[11] + -1/sB1^3*cB[4]^2*cB[8]*cB[10] + -2/sB1*cB[4]^2*cB[8]*cB[11] + -sB1*cB[4]*cB[5]*cB[7]*cB[9] + 1/sB1*cB[4]*cB[6]^2*cB[11] + cB[4]*cB[6]*cB[7]*cB[9] + 1/sB1*cB[4]*cB[6]*cB[7]*cB[10] + -sB1^2*cB[4]*cB[7]^2*cB[9] + -sB1*cB[4]*cB[7]^2*cB[10] + 2*sB1^3*cB[4]*cB[7]^2*cB[11], cB[1]*cB[4]*cB[14]^2 + -sB1^4*cB[1]*cB[7]*cB[11]*cB[14] + sB1^4*cB[1]*cB[8]*cB[11]^2 + sB1^3*cB[3]*cB[7]*cB[9]*cB[11] + sB1^2*cB[3]*cB[7]*cB[10]*cB[11] + -2*sB1^4*cB[3]*cB[7]*cB[11]^2 + -1/sB1^3*cB[4]^2*cB[10]*cB[12] + 1/sB1*cB[4]^2*cB[11]*cB[12] + 1/sB1*cB[4]^2*cB[11]*cB[14] + -1/sB1*cB[4]*cB[6]*cB[9]^2 + cB[4]*cB[6]*cB[9]*cB[11] + 1/sB1*cB[4]*cB[6]*cB[10]*cB[11] + -2*sB1*cB[4]*cB[6]*cB[11]^2 + sB1*cB[4]*cB[7]*cB[9]^2 + -2*sB1^2*cB[4]*cB[7]*cB[9]*cB[11] + 1/sB1*cB[4]*cB[7]*cB[10]^2 + -3*sB1*cB[4]*cB[7]*cB[10]*cB[11] + 2*sB1^3*cB[4]*cB[7]*cB[11]^2, cB[1]*cB[5] + 1/sB1*cB[1]*cB[6] + -2*sB1*cB[1]*cB[7] + 1/sB1^2*cB[2]*cB[4] + -1/sB1^2*cB[3]^2, cB[1]*cB[6]^2 + -2*sB1^2*cB[1]*cB[6]*cB[7] + sB1^4*cB[1]*cB[7]^2 + -sB1*cB[2]*cB[4]*cB[7] + sB1*cB[3]^2*cB[7] + -1/sB1*cB[3]*cB[4]*cB[5] + cB[3]*cB[4]*cB[7] + -1/sB1^3*cB[4]^2*cB[6] + 1/sB1*cB[4]^2*cB[7], cB[1]*cB[6]*cB[8] + -sB1^2*cB[1]*cB[7]*cB[8] + 2/sB1^2*cB[3]*cB[4]*cB[8] + -1/sB1^2*cB[3]*cB[6]^2 + -1*cB[3]*cB[6]*cB[7] + -2/sB1^3*cB[4]^2*cB[8] + 1/sB1^3*cB[4]*cB[6]^2 + sB1*cB[4]*cB[7]^2, cB[1]*cB[6]*cB[9] + 2*sB1*cB[1]*cB[7]*cB[10] + 3*sB1^3*cB[1]*cB[7]*cB[11] + -2/sB1^2*cB[2]*cB[4]*cB[10] + 2/sB1^2*cB[3]^2*cB[10] + -1*cB[3]^2*cB[11] + -1/sB1^2*cB[3]*cB[4]*cB[9] + -1/sB1^3*cB[3]*cB[4]*cB[10] + -1/sB1*cB[3]*cB[4]*cB[11] + -1/sB1^4*cB[4]^2*cB[10] + -1/sB1^2*cB[4]^2*cB[11], cB[1]*cB[6]*cB[10] + sB1^4*cB[1]*cB[7]*cB[11] + -1*cB[3]*cB[4]*cB[11] + -1/sB1^3*cB[4]^2*cB[10], cB[1]*cB[6]*cB[11] + -1*cB[1]*cB[7]*cB[10] + -2*sB1^2*cB[1]*cB[7]*cB[11] + 1/sB1^3*cB[2]*cB[4]*cB[10] + -1/sB1^3*cB[3]^2*cB[10] + 1/sB1^2*cB[3]*cB[4]*cB[11] + 1/sB1^5*cB[4]^2*cB[10], cB[1]*cB[6]*cB[14] + -sB1^2*cB[1]*cB[7]*cB[14] + cB[3]*cB[7]*cB[10] + -sB1^2*cB[3]*cB[7]*cB[11] + 1/sB1^2*cB[4]*cB[6]*cB[9] + -1*cB[4]*cB[7]*cB[9] + -1/sB1*cB[4]*cB[7]*cB[10] + sB1*cB[4]*cB[7]*cB[11], cB[1]*cB[7]*cB[8]*cB[14] + -1*cB[1]*cB[8]^2*cB[11] + -4/sB1^5*cB[4]^2*cB[8]*cB[14] + 2/sB1^5*cB[4]*cB[6]^2*cB[14] + 1/sB1^2*cB[4]*cB[6]*cB[7]*cB[13] + 1/sB1^3*cB[4]*cB[6]*cB[7]*cB[14] + 3/sB1^5*cB[4]*cB[6]*cB[8]*cB[10] + 7/sB1^3*cB[4]*cB[6]*cB[8]*cB[11] + -1*cB[4]*cB[7]^2*cB[13] + 1/sB1^3*cB[4]*cB[7]*cB[8]*cB[10] + -2/sB1*cB[4]*cB[7]*cB[8]*cB[11] + 1/sB1^4*cB[6]^3*cB[9] + -3/sB1^3*cB[6]^3*cB[11] + -1/sB1^2*cB[6]^2*cB[7]*cB[9] + -3/sB1^3*cB[6]^2*cB[7]*cB[10] + -1/sB1*cB[6]*cB[7]^2*cB[10] + -sB1*cB[6]*cB[7]^2*cB[11], cB[1]*cB[7]*cB[9] + 1/sB1*cB[1]*cB[7]*cB[10] + 2*sB1*cB[1]*cB[7]*cB[11] + -1/sB1^4*cB[2]*cB[4]*cB[10] + 1/sB1^4*cB[3]^2*cB[10] + -1/sB1^4*cB[3]*cB[4]*cB[9] + -1/sB1^3*cB[3]*cB[4]*cB[11] + -1/sB1^6*cB[4]^2*cB[10] + -1/sB1^4*cB[4]^2*cB[11], cB[1]*cB[7]*cB[10]^2 + 2*sB1^2*cB[1]*cB[7]*cB[10]*cB[11] + sB1^4*cB[1]*cB[7]*cB[11]^2 + -1/sB1^3*cB[2]*cB[4]*cB[10]^2 + 1/sB1^3*cB[3]^2*cB[10]^2 + -1/sB1^2*cB[3]*cB[4]*cB[10]*cB[11] + -1*cB[3]*cB[4]*cB[11]^2 + -1/sB1^5*cB[4]^2*cB[10]^2 + -1/sB1^3*cB[4]^2*cB[10]*cB[11], cB[1]*cB[7]*cB[14]^2 + -1*cB[1]*cB[8]*cB[11]*cB[14] + -1/sB1^3*cB[4]*cB[7]*cB[10]*cB[12] + 1/sB1*cB[4]*cB[7]*cB[11]*cB[12] + 1/sB1*cB[4]*cB[7]*cB[11]*cB[14] + 1/sB1^3*cB[4]*cB[8]*cB[10]*cB[11] + 2/sB1*cB[4]*cB[8]*cB[11]^2 + -1/sB1*cB[6]^2*cB[11]^2 + -2*sB1*cB[6]*cB[7]*cB[11]^2 + 1/sB1*cB[7]^2*cB[10]^2 + -2*sB1*cB[7]^2*cB[10]*cB[11], cB[1]*cB[8]^3*cB[11] + 4/sB1^5*cB[4]^2*cB[8]^2*cB[14] + -4/sB1^5*cB[4]*cB[6]*cB[8]^2*cB[10] + -8/sB1^3*cB[4]*cB[6]*cB[8]^2*cB[11] + -7/sB1*cB[4]*cB[7]^2*cB[8]*cB[14] + -4/sB1^3*cB[4]*cB[7]*cB[8]^2*cB[10] + -2/sB1*cB[4]*cB[7]*cB[8]^2*cB[11] + -1/sB1^5*cB[6]^4*cB[14] + -1/sB1^2*cB[6]^3*cB[7]*cB[13] + -1/sB1^3*cB[6]^3*cB[7]*cB[14] + -1/sB1^4*cB[6]^3*cB[8]*cB[9] + 3/sB1^3*cB[6]^3*cB[8]*cB[11] + 1/2*cB[6]^2*cB[7]^2*cB[13] + 7/2/sB1*cB[6]^2*cB[7]^2*cB[14] + 1/sB1^2*cB[6]^2*cB[7]*cB[8]*cB[9] + 4/sB1^3*cB[6]^2*cB[7]*cB[8]*cB[10] + 3/sB1*cB[6]^2*cB[7]*cB[8]*cB[11] + 2*sB1^2*cB[6]*cB[7]^3*cB[13] + 3/2*sB1*cB[6]*cB[7]^3*cB[14] + 4/sB1*cB[6]*cB[7]^2*cB[8]*cB[10] + 9/2*sB1*cB[6]*cB[7]^2*cB[8]*cB[11] + -3/2*sB1^4*cB[7]^4*cB[13] + -3/2*sB1^3*cB[7]^3*cB[8]*cB[11], cB[1]*cB[8]^2*cB[14] + -4/sB1*cB[4]*cB[7]*cB[8]*cB[14] + -1/sB1^3*cB[4]*cB[8]^2*cB[10] + -2/sB1*cB[4]*cB[8]^2*cB[11] + 2/sB1*cB[6]^2*cB[7]*cB[14] + 1/sB1*cB[6]^2*cB[8]*cB[11] + sB1^2*cB[6]*cB[7]^2*cB[13] + sB1*cB[6]*cB[7]^2*cB[14] + 1/sB1*cB[6]*cB[7]*cB[8]*cB[10] + 2*sB1*cB[6]*cB[7]*cB[8]*cB[11] + -sB1^4*cB[7]^3*cB[13] + -sB1^3*cB[7]^2*cB[8]*cB[11], cB[1]*cB[8]*cB[9] + sB1*cB[1]*cB[8]*cB[11] + -1/sB1^2*cB[3]*cB[6]*cB[9] + -1*cB[3]*cB[7]*cB[9] + 1/sB1^2*cB[4]*cB[5]*cB[9] + -1*cB[4]*cB[7]*cB[11], cB[1]*cB[8]*cB[10] + sB1^2*cB[1]*cB[8]*cB[11] + sB1*cB[3]*cB[7]*cB[9] + -sB1^2*cB[3]*cB[7]*cB[11] + -1/sB1*cB[4]*cB[5]*cB[9] + -1/sB1*cB[4]*cB[6]*cB[11] + -1/sB1*cB[4]*cB[7]*cB[10] + sB1*cB[4]*cB[7]*cB[11], cB[1]*cB[8]*cB[14]^2 + -1/sB1*cB[4]*cB[8]*cB[11]*cB[14] + -1/2*cB[6]^2*cB[11]*cB[13] + 1/2/sB1*cB[6]^2*cB[11]*cB[14] + 3/2*sB1*cB[6]*cB[7]*cB[11]*cB[14] + 1/2*sB1*cB[6]*cB[8]*cB[11]^2 + 1/2*sB1^4*cB[7]^2*cB[11]*cB[13] + sB1^3*cB[7]^2*cB[11]*cB[14] + 1/2*sB1^3*cB[7]*cB[8]*cB[11]^2, cB[1]*cB[12] + -1*cB[1]*cB[14] + -1/sB1*cB[2]*cB[10] + -1/sB1*cB[4]*cB[11], cB[1]*cB[13] + -1/sB1*cB[1]*cB[14] + 1/sB1^3*cB[3]*cB[10] + -1/sB1*cB[3]*cB[11] + -1/sB1^3*cB[4]*cB[9] + -1/sB1^4*cB[4]*cB[10], cB[1]*cB[14]^3 + 1/sB1*cB[4]*cB[11]*cB[12]^2 + 1/sB1*cB[4]*cB[11]*cB[12]*cB[14] + 1/sB1*cB[4]*cB[11]*cB[14]^2 + -sB1*cB[6]*cB[11]^2*cB[14] + -sB1*cB[7]*cB[10]*cB[11]*cB[12] + 2*sB1^3*cB[7]*cB[11]^2*cB[12] + sB1^3*cB[7]*cB[11]^2*cB[14] + -sB1*cB[8]*cB[10]*cB[11]^2, cB[2]*cB[4]*cB[12] + -sB1^2*cB[2]*cB[7]*cB[10] + -1*cB[3]^2*cB[12] + sB1*cB[3]*cB[7]*cB[10] + -sB1^3*cB[3]*cB[7]*cB[11] + 1/sB1*cB[4]*cB[6]*cB[9] + cB[4]*cB[6]*cB[11] + -sB1*cB[4]*cB[7]*cB[9], cB[2]*cB[5] + -sB1*cB[2]*cB[7] + -1/sB1*cB[3]*cB[5] + 1/sB1^2*cB[3]*cB[6] + -1/sB1^3*cB[4]*cB[6] + 1/sB1*cB[4]*cB[7], cB[2]*cB[6] + -1/sB1*cB[3]*cB[6] + -sB1*cB[3]*cB[7] + 1/sB1*cB[4]*cB[5] + 1/sB1^2*cB[4]*cB[6] + -1*cB[4]*cB[7], cB[2]*cB[8] + -2/sB1*cB[3]*cB[8] + 1/sB1^2*cB[4]*cB[8] + 1/sB1*cB[5]*cB[6] + -sB1^2*cB[7]^2, cB[2]*cB[9] + -1/sB1*cB[3]*cB[9] + cB[3]*cB[11] + -1/sB1*cB[4]*cB[11], cB[2]*cB[11] + 1/sB1^3*cB[3]*cB[10] + -1/sB1*cB[3]*cB[11] + -1/sB1^4*cB[4]*cB[10], cB[2]*cB[13] + -1/sB1^3*cB[4]*cB[12] + -1/sB1^2*cB[6]*cB[9] + 1/sB1*cB[6]*cB[11] + 1/sB1*cB[7]*cB[10] + -sB1*cB[7]*cB[11], cB[2]*cB[14] + -1/sB1*cB[3]*cB[12] + cB[6]*cB[11] + cB[7]*cB[10], cB[3]^2*cB[8] + -2/sB1*cB[3]*cB[4]*cB[8] + -1*cB[3]*cB[5]*cB[6] + 1/sB1*cB[3]*cB[6]^2 + 1/sB1^2*cB[4]^2*cB[8] + sB1*cB[4]*cB[5]*cB[7] + -1/sB1^2*cB[4]*cB[6]^2 + cB[4]*cB[6]*cB[7] + -sB1^2*cB[4]*cB[7]^2, cB[3]*cB[5]*cB[7] + 1/sB1^3*cB[3]*cB[6]^2 + -1/sB1*cB[3]*cB[6]*cB[7] + -sB1*cB[3]*cB[7]^2 + -1/sB1^2*cB[4]*cB[5]^2 + -1/sB1^3*cB[4]*cB[5]*cB[6] + 2/sB1*cB[4]*cB[5]*cB[7] + -1/sB1^4*cB[4]*cB[6]^2 + 2/sB1^2*cB[4]*cB[6]*cB[7] + -1*cB[4]*cB[7]^2, cB[3]*cB[5]*cB[8] + -sB1*cB[3]*cB[7]*cB[8] + -2/sB1*cB[4]*cB[5]*cB[8] + -1/sB1^2*cB[4]*cB[6]*cB[8] + 3*cB[4]*cB[7]*cB[8] + -1*cB[5]^2*cB[6] + 1/sB1*cB[5]*cB[6]^2 + sB1*cB[5]*cB[6]*cB[7] + sB1^3*cB[5]*cB[7]^2 + -sB1^2*cB[6]*cB[7]^2 + -sB1^4*cB[7]^3, cB[3]*cB[6]*cB[8] + -sB1^2*cB[3]*cB[7]*cB[8] + cB[4]*cB[5]*cB[8] + -sB1*cB[4]*cB[7]*cB[8] + -1*cB[5]*cB[6]^2 + sB1^3*cB[6]*cB[7]^2, cB[3]*cB[6]*cB[10] + sB1^4*cB[3]*cB[7]*cB[11] + -1*cB[4]*cB[6]*cB[9] + -1/sB1*cB[4]*cB[6]*cB[10] + -sB1*cB[4]*cB[6]*cB[11] + sB1^2*cB[4]*cB[7]*cB[9], cB[3]*cB[6]*cB[11] + sB1*cB[3]*cB[7]*cB[9] + -1/sB1*cB[4]*cB[5]*cB[9] + -1/sB1^2*cB[4]*cB[6]*cB[9] + -1/sB1*cB[4]*cB[6]*cB[11] + cB[4]*cB[7]*cB[9], cB[3]*cB[8]*cB[9] + 2/sB1^2*cB[4]*cB[8]*cB[10] + 3*cB[4]*cB[8]*cB[11] + -1*cB[5]*cB[6]*cB[9] + 1/sB1*cB[6]^2*cB[9] + -2*cB[6]^2*cB[11] + -2*sB1*cB[6]*cB[7]*cB[9] + -2*cB[6]*cB[7]*cB[10] + sB1^2*cB[6]*cB[7]*cB[11] + sB1^3*cB[7]^2*cB[9] + -2*sB1^4*cB[7]^2*cB[11], cB[3]*cB[8]*cB[10] + sB1*cB[4]*cB[8]*cB[11] + -sB1*cB[6]^2*cB[11] + -sB1*cB[6]*cB[7]*cB[10], cB[3]*cB[8]*cB[11] + -1/sB1^3*cB[4]*cB[8]*cB[10] + -2/sB1*cB[4]*cB[8]*cB[11] + -1/sB1^2*cB[6]^2*cB[9] + 1/sB1*cB[6]^2*cB[11] + cB[6]*cB[7]*cB[9] + 1/sB1*cB[6]*cB[7]*cB[10] + -sB1*cB[6]*cB[7]*cB[11] + sB1^3*cB[7]^2*cB[11], cB[3]*cB[8]*cB[12] + -1/sB1*cB[4]*cB[8]*cB[14] + 1/sB1*cB[6]^2*cB[14] + sB1^2*cB[6]*cB[7]*cB[13] + -sB1^4*cB[7]^2*cB[13] + -sB1^3*cB[7]^2*cB[14] + -sB1*cB[7]*cB[8]*cB[10] + -sB1^3*cB[7]*cB[8]*cB[11], cB[3]*cB[11]*cB[12] + 1/sB1^3*cB[4]*cB[10]*cB[12] + -1/sB1*cB[6]*cB[10]*cB[11] + -1/sB1*cB[7]*cB[10]^2, cB[3]*cB[13] + -1/sB1^2*cB[4]*cB[14] + -1/sB1*cB[6]*cB[9] + -sB1^2*cB[7]*cB[11], cB[3]*cB[14] + -1/sB1*cB[4]*cB[12] + sB1*cB[6]*cB[11] + sB1*cB[7]*cB[10], cB[4]*cB[5]^2*cB[8] + 2/sB1*cB[4]*cB[5]*cB[6]*cB[8] + -4*sB1*cB[4]*cB[5]*cB[7]*cB[8] + 1/sB1^2*cB[4]*cB[6]^2*cB[8] + -4*cB[4]*cB[6]*cB[7]*cB[8] + 4*sB1^2*cB[4]*cB[7]^2*cB[8] + -sB1^2*cB[5]^2*cB[6]*cB[7] + -1/sB1*cB[5]*cB[6]^3 + sB1*cB[5]*cB[6]^2*cB[7] + sB1^3*cB[5]*cB[6]*cB[7]^2 + sB1^5*cB[5]*cB[7]^3 + sB1^2*cB[6]^2*cB[7]^2 + -sB1^4*cB[6]*cB[7]^3 + -sB1^6*cB[7]^4, cB[4]*cB[6]*cB[8]*cB[14] + -sB1^2*cB[4]*cB[7]*cB[8]*cB[14] + -1/2*cB[4]*cB[8]^2*cB[10] + -1/2*sB1^2*cB[4]*cB[8]^2*cB[11] + -1/2*cB[6]^3*cB[14] + -1/4*sB1^3*cB[6]^2*cB[7]*cB[13] + 1/4*sB1^2*cB[6]^2*cB[7]*cB[14] + 1/2*sB1^5*cB[6]*cB[7]^2*cB[13] + 1/4*sB1^4*cB[6]*cB[7]^2*cB[14] + 1/2*sB1^2*cB[6]*cB[7]*cB[8]*cB[10] + 3/4*sB1^4*cB[6]*cB[7]*cB[8]*cB[11] + -1/4*sB1^7*cB[7]^3*cB[13] + -1/4*sB1^6*cB[7]^2*cB[8]*cB[11], cB[4]*cB[8]*cB[9] + 1/sB1*cB[4]*cB[8]*cB[10] + 2*sB1*cB[4]*cB[8]*cB[11] + -sB1*cB[6]^2*cB[11] + -sB1^2*cB[6]*cB[7]*cB[9] + -sB1*cB[6]*cB[7]*cB[10] + -sB1^5*cB[7]^2*cB[11], cB[4]*cB[8]*cB[10]^2 + 2*sB1^2*cB[4]*cB[8]*cB[10]*cB[11] + sB1^4*cB[4]*cB[8]*cB[11]^2 + -sB1^2*cB[6]^2*cB[10]*cB[11] + -sB1^2*cB[6]*cB[7]*cB[10]^2 + -sB1^6*cB[6]*cB[7]*cB[11]^2 + -sB1^6*cB[7]^2*cB[10]*cB[11], cB[4]*cB[8]*cB[12] + -1*cB[4]*cB[8]*cB[14] + 1/2*sB1*cB[6]^2*cB[13] + 1/2*cB[6]^2*cB[14] + -1/2*sB1^2*cB[6]*cB[7]*cB[14] + -1/2*sB1^2*cB[6]*cB[8]*cB[11] + -1/2*sB1^5*cB[7]^2*cB[13] + -sB1^2*cB[7]*cB[8]*cB[10] + -1/2*sB1^4*cB[7]*cB[8]*cB[11], cB[4]*cB[8]*cB[13] + -1/sB1*cB[4]*cB[8]*cB[14] + -1/2*cB[6]^2*cB[13] + 1/2/sB1*cB[6]^2*cB[14] + 1/2*sB1*cB[6]*cB[7]*cB[14] + 1/2*sB1*cB[6]*cB[8]*cB[11] + -1/2*sB1^4*cB[7]^2*cB[13] + -1/2*sB1^3*cB[7]*cB[8]*cB[11], cB[4]*cB[8]*cB[14]^2 + -1/2*cB[6]^2*cB[14]^2 + -1/4*sB1^3*cB[6]*cB[7]*cB[13]*cB[14] + -1/4*sB1^2*cB[6]*cB[7]*cB[14]^2 + -1/4*sB1^3*cB[6]*cB[8]*cB[11]*cB[13] + -1/4*sB1^2*cB[6]*cB[8]*cB[11]*cB[14] + 1/4*sB1^5*cB[7]^2*cB[13]*cB[14] + 1/4*sB1^5*cB[7]*cB[8]*cB[11]*cB[13] + 3/4*sB1^4*cB[7]*cB[8]*cB[11]*cB[14] + 1/4*sB1^4*cB[8]^2*cB[11]^2, cB[5]*cB[10] + -sB1*cB[6]*cB[11] + -sB1*cB[7]*cB[10] + sB1^3*cB[7]*cB[11], cB[5]*cB[11] + -1/sB1^2*cB[6]*cB[9] + cB[7]*cB[9] + -sB1*cB[7]*cB[11], cB[5]*cB[12] + 1/sB1*cB[6]*cB[14] + -sB1*cB[7]*cB[12] + -sB1*cB[7]*cB[14], cB[5]*cB[13] + -1/sB1^2*cB[6]*cB[14] + -1/sB1*cB[8]*cB[9] + -1*cB[8]*cB[11], cB[5]*cB[14] + cB[6]*cB[13] + -sB1^2*cB[7]*cB[13] + -sB1*cB[7]*cB[14], cB[6]*cB[9]*cB[13] + -1*cB[6]*cB[11]*cB[14] + -sB1^2*cB[7]*cB[9]*cB[13] + sB1^3*cB[7]*cB[11]*cB[13] + -sB1*cB[8]*cB[9]*cB[11] + -sB1^2*cB[8]*cB[11]^2, cB[6]*cB[12] + sB1*cB[6]*cB[13] + -sB1^3*cB[7]*cB[13] + -sB1^2*cB[7]*cB[14] + -1*cB[8]*cB[10] + -sB1^2*cB[8]*cB[11], cB[6]*cB[13]^2 + 1/sB1^2*cB[6]*cB[14]^2 + -sB1^2*cB[7]*cB[13]^2 + -sB1*cB[7]*cB[13]*cB[14] + -sB1*cB[8]*cB[11]*cB[13] + cB[8]*cB[11]*cB[14], cB[9]*cB[10] + -sB1^3*cB[11]^2, cB[9]*cB[12] + sB1*cB[11]*cB[14], cB[9]*cB[14] + sB1^2*cB[11]*cB[13], cB[10]*cB[13] + sB1*cB[11]*cB[14], cB[10]*cB[14] + sB1^2*cB[11]*cB[12], cB[12]*cB[13] + -1/sB1*cB[14]^2 ]>,
  <"st091_2211_2", "CANDIDATE", [ RB | cB[2] + -1/sB1^2*cB[4], cB[3] + -1/sB1*cB[4], cB[5] + -sB1*cB[7], cB[6] + -sB1^2*cB[7], cB[9] + -sB1*cB[11], cB[10] + -sB1^2*cB[11], cB[12] + cB[14], cB[13] + 1/sB1*cB[14] ]>,
  <"st091_2211_5", "CANDIDATE", [ RB | cB[1]*cB[6] + sB1^2*cB[1]*cB[7] + -1/sB1^2*cB[3]*cB[4] + -1/sB1^3*cB[4]^2, cB[1]*cB[8] + -1/sB1^3*cB[4]*cB[6], cB[1]*cB[14] + 1/sB1*cB[4]*cB[11], cB[2] + -1/sB1^2*cB[4], cB[3]*cB[8] + 1/sB1*cB[4]*cB[8] + -1/sB1*cB[6]^2 + -sB1*cB[6]*cB[7], cB[3]*cB[14] + 1/sB1*cB[4]*cB[14] + sB1*cB[6]*cB[11] + sB1^3*cB[7]*cB[11], cB[5] + -1/sB1*cB[6], cB[6]*cB[14] + sB1^2*cB[8]*cB[11], cB[9] + sB1*cB[11], cB[10] + sB1^2*cB[11], cB[12] + -1*cB[14], cB[13] + -1/sB1*cB[14] ]>,
  <"st091_2211_6", "CANDIDATE", [ RB | cB[1]*cB[6] + sB1^2*cB[1]*cB[7] + -1/sB1^2*cB[3]*cB[4] + -1/sB1^3*cB[4]^2, cB[1]*cB[8] + -1/sB1^3*cB[4]*cB[6], cB[1]*cB[14] + 1/sB1*cB[4]*cB[11], cB[2] + -1/sB1^2*cB[4], cB[3]*cB[8] + 1/sB1*cB[4]*cB[8] + -1/sB1*cB[6]^2 + -sB1*cB[6]*cB[7], cB[3]*cB[14] + 1/sB1*cB[4]*cB[14] + sB1*cB[6]*cB[11] + sB1^3*cB[7]*cB[11], cB[5] + -1/sB1*cB[6], cB[6]*cB[14] + sB1^2*cB[8]*cB[11], cB[9] + -sB1*cB[11], cB[10] + -sB1^2*cB[11], cB[12] + cB[14], cB[13] + 1/sB1*cB[14] ]>,
  <"st091_2211_7", "CANDIDATE", [ RB | cB[1]*cB[6] + sB1^2*cB[1]*cB[7] + -1/sB1^2*cB[3]*cB[4] + -1/sB1^3*cB[4]^2, cB[1]*cB[8] + -1/sB1^3*cB[4]*cB[6], cB[2] + -1/sB1^2*cB[4], cB[3]*cB[8] + 1/sB1*cB[4]*cB[8] + -1/sB1*cB[6]^2 + -sB1*cB[6]*cB[7], cB[3]*cB[13] + -1/sB1*cB[4]*cB[13] + 1/sB1^2*cB[6]*cB[10] + -1*cB[7]*cB[10], cB[3]*cB[14] + -1/sB1*cB[4]*cB[14] + sB1*cB[6]*cB[11] + -sB1^3*cB[7]*cB[11], cB[4]*cB[8]*cB[13] + -1/2*cB[6]^2*cB[13] + -1/2*sB1^2*cB[6]*cB[7]*cB[13] + -1/2/sB1*cB[6]*cB[8]*cB[10] + 1/2*sB1*cB[7]*cB[8]*cB[10], cB[4]*cB[8]*cB[14] + -1/2*cB[6]^2*cB[14] + -1/2*sB1^2*cB[6]*cB[7]*cB[14] + -1/2*sB1^2*cB[6]*cB[8]*cB[11] + 1/2*sB1^4*cB[7]*cB[8]*cB[11], cB[5] + -1/sB1*cB[6], cB[9] + 1/sB1*cB[10], cB[10]^2 + sB1^4*cB[11]^2, cB[10]*cB[13] + sB1*cB[11]*cB[14], cB[10]*cB[14] + -sB1^3*cB[11]*cB[13], cB[12] + sB1*cB[13], cB[13]^2 + 1/sB1^2*cB[14]^2 ]>,
  <"st091_2211_7g1", "CANDIDATE", [ cB[1]*cB[6] + sB1^2*cB[1]*cB[7] + -1/sB1^2*cB[3]*cB[4] + -1/sB1^3*cB[4]^2, cB[1]*cB[8] + -1/sB1^3*cB[4]*cB[6], cB[2] + -1/sB1^2*cB[4], cB[3]*cB[8] + 1/sB1*cB[4]*cB[8] + -1/sB1*cB[6]^2 + -sB1*cB[6]*cB[7], cB[3]*cB[14] + -1/sB1*cB[4]*cB[14] + sB1*cB[6]*cB[11] + -sB1^3*cB[7]*cB[11], cB[4]*cB[8]*cB[14] + -1/2*cB[6]^2*cB[14] + -1/2*sB1^2*cB[6]*cB[7]*cB[14] + -1/2*sB1^2*cB[6]*cB[8]*cB[11] + 1/2*sB1^4*cB[7]*cB[8]*cB[11], cB[5] + -1/sB1*cB[6], cB[9] + zB*sB1*cB[11], cB[10] + -zB*sB1^2*cB[11], cB[12] + zB*cB[14], cB[13] + -zB/sB1*cB[14] ]>,
  <"st091_2211_7g2", "CANDIDATE", [ cB[1]*cB[6] + sB1^2*cB[1]*cB[7] + -1/sB1^2*cB[3]*cB[4] + -1/sB1^3*cB[4]^2, cB[1]*cB[8] + -1/sB1^3*cB[4]*cB[6], cB[2] + -1/sB1^2*cB[4], cB[3]*cB[8] + 1/sB1*cB[4]*cB[8] + -1/sB1*cB[6]^2 + -sB1*cB[6]*cB[7], cB[3]*cB[14] + -1/sB1*cB[4]*cB[14] + sB1*cB[6]*cB[11] + -sB1^3*cB[7]*cB[11], cB[4]*cB[8]*cB[14] + -1/2*cB[6]^2*cB[14] + -1/2*sB1^2*cB[6]*cB[7]*cB[14] + -1/2*sB1^2*cB[6]*cB[8]*cB[11] + 1/2*sB1^4*cB[7]*cB[8]*cB[11], cB[5] + -1/sB1*cB[6], cB[9] + -zB*sB1*cB[11], cB[10] + zB*sB1^2*cB[11], cB[12] + -zB*cB[14], cB[13] + zB/sB1*cB[14] ]> *];
// ---- stage U tail: is family A (generic point) in the CLOSURE of a family Z of a stratum
// with fewer atoms (an ordinary, non-twist degeneration)?  Same containment test as stage T,
// with no twist, against the closure of Z in (s-torus) x (coefficients): Z's generators
// with denominators cleared, saturated by the denominators and the s-variables.  A hit:
// Y_A lies in the boundary of the bigger family Z (Y_A is then not a component).
tT := Realtime();
Dd := D;
cont := func< w | [ #[p : p in [1..Dd] | w[p] eq i] : i in [1..Dd] ] >;
rotw := func< w | [w[D]] cat w[1..D-1] >;
live := [ k : k in [1..NC] | pt[k] ne 0 ];
// no twist: the generic point of A itself
Ft2 := Ft;
if not assigned K1 then K1 := K; end if;
toFt2 := func< x | Ft!(K1!x) >;
omt := omega; etat := etaF;
// UBASIS (optional, a D x D matrix C over K): rewrite omega in the basis y with x_d = sum_k C[k,d] y_k (an element of the
// centraliser of the Nakayama automorphism, e.g. the eigenbasis of a first-order splitting of a repeated eigenvalue)
if assigned UDIAG and UDIAG and assigned w0 then
    ov := [ KK!0 : k in [1..D^4] ]; ovr := ov;
    for w in Keys(omt) do ov[w4i(w[1], w[2], w[3], w[4])] := Spec(omt[w]); ovr[w4i(w[4], w[3], w[2], w[1])] := Spec(omt[w]); end for;
    printf "UDIAG omega vs w0: proportional %o, reversed proportional %o, supports equal %o\n",
        Rank(Matrix(KK, [ov, w0])) eq 1, Rank(Matrix(KK, [ovr, w0])) eq 1, { k : k in [1..D^4] | ov[k] ne 0 } eq { k : k in [1..D^4] | w0[k] ne 0 };
end if;
if assigned UBASIS then
    // UBASIS is computed at the specialisation Spec of the generic point (stageOb2 NAK block): run the containment
    // test at that same point (for a rigid A every point is the same algebra up to the torus, so a hit is a certificate)
    if assigned UFIELD then UF := UFIELD; else UF := KK; end if;
    Ft2 := UF; toFt2 := func< x | UF!(KK!(K1!x)) >;
    om1 := AssociativeArray(); for w in Keys(omt) do om1[w] := UF!Spec(omt[w]); end for; omt := om1;
    // eta in the y-basis: y_k = sum_d Binv[d,k] x_d (Binv = UBASIS^-1) lies in one eta-eigenspace of the x_d
    Binv := UBASIS^-1;
    etat := [ UF!Spec(etaF[ Min([ d : d in [1..D] | Binv[d, k] ne 0 ]) ]) : k in [1..D] ];
    assert forall{ <d, k> : d, k in [1..D] | Binv[d, k] eq 0 or UF!Spec(etaF[d]) eq etat[k] };
    om2 := AssociativeArray();
    for w in Keys(omt) do
        if omt[w] eq 0 then continue; end if;
        for u1, u2, u3, u4 in [1..D] do
            cf := UBASIS[u1, w[1]] * UBASIS[u2, w[2]] * UBASIS[u3, w[3]] * UBASIS[u4, w[4]];
            if cf ne 0 then
                uu := [u1, u2, u3, u4];
                if IsDefined(om2, uu) then om2[uu] +:= Ft2!cf * omt[w]; else om2[uu] := Ft2!cf * omt[w]; end if;
            end if;
        end for;
    end for;
    omt := AssociativeArray(); for w in Keys(om2) do if om2[w] ne 0 then omt[w] := om2[w]; end if; end for;
    printf "UBASIS applied: %o words\n", #Keys(omt);
end if;
// closure of each target component in (s-torus) x (coefficient space): clear denominators,
// saturate by the denominators and by the s-variables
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
AllRotB := {};
for k in [1..NCB] do w := WordsB[k]; for st in [1..D] do Include(~AllRotB, w); w := rotw(w); end for; end for;
mB := #PB;
if mB gt 0 then
    QinvB := Transpose(Solution(Transpose(Matrix(Integers(), mB, D, PB)), IdentityMatrix(Integers(), mB)));
else
    QinvB := IdentityMatrix(Integers(), D);
end if;
sigmas := [ k : k in [1..Max(N,1)] | Gcd(k, Max(N,1)) eq 1 ];
if Degree(K) eq 1 then sigHom := func< k, x | x >;
else sigHom := func< k, x | (hom< K -> K | z^k >)(x) >; end if;

function EvalFB(x, k, sp)
    if mB eq 0 then return toFt2(sigHom(k, x)); end if;
    ev := func< f | &+[ Ft2 | toFt2(sigHom(k, cs[i])) * &*[ Ft2 | sp[j]^Degree(ms[i], j) : j in [1..mB] ] : i in [1..#cs] ]
                    where cs, ms := CoefficientsAndMonomials(f) >;
    return ev(Numerator(x)) / ev(Denominator(x));
end function;

function ContainedB(etap, omp, k, GensB)
    zk := toFt2(sigHom(k, zB));
    sp := [];
    if mB gt 0 then
        y := [ etap[i] / zk^EB[i] : i in [1..D] ];
        sp := [ &*[ Ft2 | y[i]^QinvB[i, j] : i in [1..D] ] : j in [1..mB] ];
    end if;
    if exists{ i : i in [1..D] | zk^EB[i] * &*[ Ft2 | sp[j]^PB[j][i] : j in [1..mB] ] ne etap[i] } then
        return "eta_off_stratum";
    end if;
    if exists{ w : w in Keys(omp) | omp[w] ne 0 and w notin AllRotB } then return "support_off_stratum"; end if;
    cp := [ IsDefined(omp, WordsB[j]) select omp[WordsB[j]] else Ft2!0 : j in [1..NCB] ];
    for g in GensB do      // closure generators in K[s, c]
        cs, ms := CoefficientsAndMonomials(g);
        val := &+[ Ft2 | toFt2(sigHom(k, cs[i])) * &*[ Ft2 | sp[j]^Degree(ms[i], PRc.j) : j in [1..mB] ]
                         * &*[ Ft2 | cp[j]^Degree(ms[i], PRc.(mB + j)) : j in [1..NCB] ] : i in [1..#cs] ];
        if val ne 0 then return "not_contained"; end if;
    end for;
    return "CONTAINED";
end function;

if assigned UDIAG and UDIAG then
    best := 10^6; bestpi := Id(Sym(D)); bestoff := [];
    for pi in Sym(D) do
        off := [ [ w[p]^pi : p in [1..D] ] : w in Keys(omt) | omt[w] ne 0 and [ w[p]^pi : p in [1..D] ] notin AllRotB ];
        if #off lt best then best := #off; bestpi := pi; bestoff := off; end if;
    end for;
    printf "UDIAG %o omega words %o, allowed words in B %o; best permutation %o leaves %o words outside: %o\n", label,
        #[ w : w in Keys(omt) | omt[w] ne 0 ], #AllRotB, [ i^bestpi : i in [1..D] ], best, bestoff;
end if;
hits := []; reasons := {};
for pi in Sym(D) do
    etap := [ Ft2!0 : i in [1..D] ];
    for i in [1..D] do etap[i^pi] := etat[i]; end for;
    omp := AssociativeArray();
    for w in Keys(omt) do omp[[ w[p]^pi : p in [1..D] ]] := omt[w]; end for;
    if exists{ w : w in Keys(omp) | omp[w] ne 0 and w notin AllRotB } then Include(~reasons, "support"); continue; end if;
    for k in sigmas do
        for bi in [1..#OthersB] do
            st := ContainedB(etap, omp, k, ClosB[bi]);
            Include(~reasons, st);
            if st eq "CONTAINED" then
                Append(~hits, OthersB[bi][1] cat ":" cat OthersB[bi][2]);
                printf "UCONTAINED %o %o %o pi=%o k=%o\n", label, OthersB[bi][1], OthersB[bi][2], [ i^pi : i in [1..D] ], k;
            end if;
        end for;
    end for;
end for;
printf "URESULT %o target_stratum %o hits %o reasons %o (%.1os)\n", label, StratumB, Setseq(Set(hits)), reasons, Realtime(tT);
printf "UDONE %o\n", label;
quit;
