load "SolvePipeline.m";
DoHilbert := true;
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
Gens := [ R | c[9], c[13]*c[14]+z^7*c[15]^2, c[12]*c[14]-z^6*c[10]*c[15], c[11]*c[14]+z*c[12]*c[15], c[6]*c[14]-z^2*c[7]*c[14]-c[5]*c[15]+z*c[7]*c[15], c[2]*c[14]+z^7*c[3]*c[14]-z^6*c[3]*c[15]+z^5*c[4]*c[15], c[12]*c[13]-z^6*c[11]*c[15], c[10]*c[13]+z*c[12]*c[15], c[5]*c[13]-z*c[7]*c[13]+z^7*c[6]*c[15]+z*c[7]*c[15], c[3]*c[13]+z^7*c[4]*c[13]+z*c[2]*c[15]-c[3]*c[15], c[10]*c[11]-z^3*c[12]^2, c[8]*c[11]-z^2*c[8]*c[12]-c[6]*c[13]-z*c[5]*c[15], c[7]*c[11]-c[6]*c[12]+z^6*c[4]*c[13]+z^7*c[3]*c[15], c[5]*c[11]-z^3*c[7]*c[12]+z^7*c[4]*c[13]-c[3]*c[15], c[3]*c[11]+z^7*c[4]*c[11]-z^3*c[2]*c[12]+z^2*c[3]*c[12], c[2]*c[11]-c[4]*c[12]-z*c[1]*c[13]-z*c[1]*c[15], c[8]*c[10]-z*c[8]*c[12]-z*c[5]*c[14]+z^7*c[6]*c[15], c[7]*c[10]-c[5]*c[12]+z^7*c[3]*c[14]+z^5*c[4]*c[15], c[6]*c[10]-z^3*c[7]*c[12]-z*c[3]*c[14]+z^7*c[4]*c[15], c[4]*c[10]-z^3*c[2]*c[12]-z^3*c[1]*c[14]-z^2*c[1]*c[15], c[2]*c[10]+z^7*c[3]*c[10]-c[3]*c[12]-z^7*c[4]*c[12], c[5]*c[6]-z^3*c[7]^2+z*c[2]*c[8]-2*c[3]*c[8]-z^7*c[4]*c[8], c[4]*c[5]+z*c[2]*c[6]-c[3]*c[6]-z^7*c[4]*c[6]-z^2*c[3]*c[7]-z*c[4]*c[7], c[2]*c[5]+z^7*c[3]*c[5]-z^6*c[3]*c[6]+z^5*c[4]*c[6]-z*c[2]*c[7]-z^7*c[4]*c[7], c[3]^2-c[2]*c[4]-z^2*c[1]*c[5]-z*c[1]*c[6]+2*z^3*c[1]*c[7], c[7]^2*c[14]+z^4*c[4]*c[8]*c[14]-z^6*c[5]*c[7]*c[15]+z^5*c[2]*c[8]*c[15]-z^4*c[3]*c[8]*c[15]+z^3*c[4]*c[8]*c[15], c[5]*c[7]*c[14]+z^6*c[3]*c[8]*c[14]-z^6*c[5]^2*c[15]+z^6*c[2]*c[8]*c[15], c[3]*c[7]*c[14]-c[1]*c[8]*c[14]-z^6*c[3]*c[5]*c[15]+z^6*c[2]*c[6]*c[15]-z^6*c[4]*c[7]*c[15]+z^7*c[1]*c[8]*c[15], c[3]*c[4]*c[14]-z^4*c[1]*c[7]*c[14]-z^6*c[4]^2*c[15]-z*c[1]*c[6]*c[15], c[7]^2*c[13]+z^6*c[2]*c[8]*c[13]-z^6*c[6]*c[7]*c[15]+z^6*c[2]*c[8]*c[15]-z^5*c[3]*c[8]*c[15]+z^4*c[4]*c[8]*c[15], c[6]*c[7]*c[13]+z^6*c[4]*c[8]*c[13]-z^6*c[6]^2*c[15]+c[2]*c[8]*c[15]+z^7*c[3]*c[8]*c[15]+z^6*c[4]*c[8]*c[15], c[4]*c[7]*c[13]-z*c[1]*c[8]*c[13]+c[2]*c[6]*c[15]-z^6*c[4]*c[6]*c[15]-c[4]*c[7]*c[15]-z*c[1]*c[8]*c[15], c[2]*c[6]*c[13]-z*c[1]*c[8]*c[13]+2*c[2]*c[6]*c[15]+z^7*c[3]*c[6]*c[15]-2*z^6*c[4]*c[6]*c[15]+z^2*c[2]*c[7]*c[15]-z*c[3]*c[7]*c[15]-2*c[4]*c[7]*c[15]-z*c[1]*c[8]*c[15], c[4]^2*c[13]-z^3*c[1]*c[6]*c[13]+z*c[3]*c[4]*c[15]-z^5*c[1]*c[7]*c[15], c[2]*c[4]*c[13]-z^3*c[1]*c[7]*c[13]+z*c[2]*c[3]*c[15]-z^2*c[1]*c[5]*c[15], c[6]*c[8]*c[12]-z^2*c[7]*c[8]*c[12]-z^6*c[6]^2*c[15]-z*c[5]*c[7]*c[15]+c[2]*c[8]*c[15]+z^6*c[4]*c[8]*c[15], c[5]*c[8]*c[12]-z*c[7]*c[8]*c[12]-z^7*c[5]^2*c[15]+z^7*c[6]*c[7]*c[15]+z^7*c[2]*c[8]*c[15]-z^5*c[4]*c[8]*c[15], c[3]*c[8]*c[12]+z^7*c[4]*c[8]*c[12]-z^7*c[3]*c[5]*c[15]+z^7*c[2]*c[6]*c[15], c[2]*c[8]*c[12]+z^6*c[4]*c[8]*c[12]-z^6*c[3]*c[5]*c[15]+2*z^6*c[2]*c[6]*c[15]+z^4*c[4]*c[6]*c[15]-z^7*c[3]*c[7]*c[15]-z^6*c[4]*c[7]*c[15], c[3]*c[6]*c[12]+z^7*c[4]*c[6]*c[12]-z^3*c[2]*c[7]*c[12]+z^2*c[3]*c[7]*c[12]+z*c[1]*c[5]*c[15]+c[1]*c[6]*c[15]-2*z^2*c[1]*c[7]*c[15], c[2]*c[6]*c[12]-c[4]*c[7]*c[12]+c[1]*c[5]*c[15]-z*c[1]*c[7]*c[15], c[2]*c[3]*c[12]+z^5*c[4]^2*c[12]-z*c[1]*c[5]*c[12]+c[1]*c[6]*c[12]-z^7*c[1]*c[3]*c[15]+z^6*c[1]*c[4]*c[15], c[2]^2*c[12]+z^5*c[3]*c[4]*c[12]-c[1]*c[5]*c[12]-z^7*c[1]*c[6]*c[12]-z^7*c[1]*c[2]*c[15]+z^6*c[1]*c[3]*c[15], c[4]^2*c[11]-z^3*c[1]*c[6]*c[11]-z^3*c[3]*c[4]*c[12]+z^7*c[1]*c[7]*c[12], c[3]*c[6]*c[7]+z^7*c[4]*c[6]*c[7]-z^3*c[2]*c[7]^2+z^2*c[3]*c[7]^2+z*c[2]^2*c[8]-2*c[2]*c[3]*c[8]-2*z^7*c[2]*c[4]*c[8]+2*z^6*c[3]*c[4]*c[8]-z^5*c[4]^2*c[8]+z*c[1]*c[5]*c[8]+c[1]*c[6]*c[8]-2*z^2*c[1]*c[7]*c[8], c[2]*c[6]*c[7]-c[4]*c[7]^2+z^7*c[2]*c[3]*c[8]-z^6*c[2]*c[4]*c[8]+z^5*c[3]*c[4]*c[8]-z^4*c[4]^2*c[8]+c[1]*c[5]*c[8]-z*c[1]*c[7]*c[8], c[3]*c[6]^2+z^7*c[4]*c[6]^2+z*c[4]*c[6]*c[7]+z^5*c[2]*c[7]^2-z^4*c[3]*c[7]^2-z^3*c[4]*c[7]^2-z^3*c[2]^2*c[8]+2*z^2*c[2]*c[3]*c[8]-2*z*c[2]*c[4]*c[8]-z^7*c[4]^2*c[8]-z^3*c[1]*c[5]*c[8]-2*z^2*c[1]*c[6]*c[8]+3*z^4*c[1]*c[7]*c[8], c[2]*c[6]^2-c[4]*c[6]*c[7]-c[2]*c[4]*c[8]-z^6*c[4]^2*c[8]-z*c[1]*c[6]*c[8]+z^3*c[1]*c[7]*c[8], c[2]*c[4]*c[6]-z^6*c[4]^2*c[6]-z*c[1]*c[6]^2-z*c[3]*c[4]*c[7]-c[4]^2*c[7]+z^5*c[1]*c[7]^2-z^3*c[1]*c[2]*c[8]+z^2*c[1]*c[3]*c[8], c[2]*c[3]*c[6]-z^6*c[3]*c[4]*c[6]-c[1]*c[6]^2-z*c[2]*c[4]*c[7]-c[3]*c[4]*c[7]+z^4*c[1]*c[7]^2-z*c[1]*c[3]*c[8]+c[1]*c[4]*c[8], c[2]^2*c[6]+z^4*c[4]^2*c[6]-z^7*c[1]*c[6]^2-z*c[2]*c[3]*c[7]-c[2]*c[4]*c[7]-z^7*c[3]*c[4]*c[7]-z^6*c[4]^2*c[7]+z^2*c[1]*c[5]*c[7]-z*c[1]*c[6]*c[7]-z^3*c[1]*c[7]^2+z*c[1]*c[2]*c[8]-2*c[1]*c[3]*c[8]-z^7*c[1]*c[4]*c[8], c[8]*c[12]^3-z^7*c[5]*c[12]^2*c[15]-z^6*c[6]*c[12]^2*c[15]+c[7]*c[12]^2*c[15]-z^6*c[2]*c[12]*c[15]^2-z^5*c[3]*c[12]*c[15]^2-z^4*c[4]*c[12]*c[15]^2-z^5*c[1]*c[15]^3, c[8]^2*c[12]^2+2*c[7]*c[8]*c[12]*c[15]+z^6*c[5]^2*c[15]^2+z^4*c[6]^2*c[15]^2-c[7]^2*c[15]^2-2*z^6*c[2]*c[8]*c[15]^2-2*z^4*c[4]*c[8]*c[15]^2, c[7]*c[8]*c[12]^2-z^7*c[5]*c[7]*c[12]*c[15]-z^6*c[6]*c[7]*c[12]*c[15]+c[7]^2*c[12]*c[15]+z^4*c[4]*c[8]*c[12]*c[15]+z^4*c[2]*c[6]*c[15]^2+z^2*c[4]*c[6]*c[15]^2-z^5*c[3]*c[7]*c[15]^2-z^4*c[4]*c[7]*c[15]^2-z^5*c[1]*c[8]*c[15]^2, c[4]*c[8]*c[12]^2-z^6*c[4]*c[6]*c[12]*c[15]+z^2*c[2]*c[7]*c[12]*c[15]+c[4]*c[7]*c[12]*c[15]-z*c[1]*c[8]*c[12]*c[15]-c[1]*c[5]*c[15]^2+2*z*c[1]*c[7]*c[15]^2, c[1]*c[8]*c[12]^2-z^5*c[2]*c[4]*c[12]*c[15]-z^4*c[3]*c[4]*c[12]*c[15]-z^3*c[4]^2*c[12]*c[15]-z^7*c[1]*c[5]*c[12]*c[15]+z^6*c[1]*c[6]*c[12]*c[15]-c[1]*c[7]*c[12]*c[15]-z^4*c[1]*c[4]*c[15]^2, c[2]*c[4]*c[12]^2-z^7*c[3]*c[4]*c[12]^2-z^6*c[4]^2*c[12]^2-2*z*c[1]*c[6]*c[12]^2-2*z^3*c[1]*c[7]*c[12]^2-z*c[1]*c[2]*c[12]*c[15]-c[1]*c[3]*c[12]*c[15]-c[1]^2*c[15]^2, c[7]^2*c[8]*c[12]+z^4*c[4]*c[8]^2*c[12]-z^7*c[5]*c[7]^2*c[15]-z^6*c[6]*c[7]^2*c[15]+c[7]^3*c[15]+z^4*c[2]*c[6]*c[8]*c[15]+z^2*c[4]*c[6]*c[8]*c[15]+2*z^6*c[2]*c[7]*c[8]*c[15]-z^5*c[3]*c[7]*c[8]*c[15]+z^4*c[4]*c[7]*c[8]*c[15]-z^5*c[1]*c[8]^2*c[15], c[4]*c[7]*c[8]*c[12]-z*c[1]*c[8]^2*c[12]-z^6*c[4]*c[6]*c[7]*c[15]+z^2*c[2]*c[7]^2*c[15]+c[4]*c[7]^2*c[15]-c[2]^2*c[8]*c[15]-z^7*c[2]*c[3]*c[8]*c[15]+3*z^6*c[2]*c[4]*c[8]*c[15]-z^5*c[3]*c[4]*c[8]*c[15]+2*z^4*c[4]^2*c[8]*c[15]-c[1]*c[5]*c[8]*c[15]+2*z*c[1]*c[7]*c[8]*c[15], c[4]^2*c[8]*c[12]-z^5*c[1]*c[7]*c[8]*c[12]+z*c[1]*c[6]^2*c[15]-z^4*c[1]*c[5]*c[7]*c[15]+z^3*c[1]*c[6]*c[7]*c[15]+z^3*c[1]*c[2]*c[8]*c[15]-z^2*c[1]*c[3]*c[8]*c[15]-z*c[1]*c[4]*c[8]*c[15], c[2]*c[4]*c[7]*c[12]-z^7*c[3]*c[4]*c[7]*c[12]-z^6*c[4]^2*c[7]*c[12]-2*z*c[1]*c[6]*c[7]*c[12]-2*z^3*c[1]*c[7]^2*c[12]-z^7*c[1]*c[4]*c[8]*c[12]-z^7*c[1]*c[2]*c[6]*c[15]-z^5*c[1]*c[4]*c[6]*c[15]-c[1]*c[3]*c[7]*c[15]-c[1]^2*c[8]*c[15], c[4]^2*c[6]*c[12]-z^3*c[1]*c[6]^2*c[12]-z^3*c[3]*c[4]*c[7]*c[12]+z^7*c[1]*c[7]^2*c[12]-z^2*c[1]*c[3]*c[6]*c[15]+z^3*c[1]*c[4]*c[7]*c[15], c[2]*c[4]^2*c[12]-z^7*c[3]*c[4]^2*c[12]-z^6*c[4]^3*c[12]-2*z*c[1]*c[4]*c[6]*c[12]-2*z^3*c[1]*c[4]*c[7]*c[12]+z^4*c[1]^2*c[8]*c[12]-z^7*c[1]*c[4]^2*c[15]+z^3*c[1]^2*c[5]*c[15]-z^2*c[1]^2*c[6]*c[15]-z^4*c[1]^2*c[7]*c[15], c[2]*c[4]*c[7]^2-z^7*c[3]*c[4]*c[7]^2-z^6*c[4]^2*c[7]^2-2*z*c[1]*c[6]*c[7]^2-2*z^3*c[1]*c[7]^3+z^6*c[2]^2*c[4]*c[8]+2*z^4*c[2]*c[4]^2*c[8]+z^2*c[4]^3*c[8]-z^7*c[1]*c[2]*c[6]*c[8]-z^5*c[1]*c[4]*c[6]*c[8]+2*z*c[1]*c[2]*c[7]*c[8]-c[1]*c[3]*c[7]*c[8]-3*z^7*c[1]*c[4]*c[7]*c[8]-c[1]^2*c[8]^2, c[2]*c[3]*c[7]^2+z^5*c[4]^2*c[7]^2-z*c[1]*c[5]*c[7]^2+c[1]*c[6]*c[7]^2+z^6*c[2]^2*c[3]*c[8]-z^5*c[2]^2*c[4]*c[8]+2*z^4*c[2]*c[3]*c[4]*c[8]-2*z^3*c[2]*c[4]^2*c[8]+z^2*c[3]*c[4]^2*c[8]-z*c[4]^3*c[8]-z^6*c[1]*c[3]*c[5]*c[8]+z^6*c[1]*c[2]*c[6]*c[8]-2*z^7*c[1]*c[3]*c[7]*c[8]+2*z^6*c[1]*c[4]*c[7]*c[8], c[2]^2*c[7]^2+z^5*c[3]*c[4]*c[7]^2-c[1]*c[5]*c[7]^2-z^7*c[1]*c[6]*c[7]^2+z^6*c[2]^3*c[8]-z^5*c[2]^2*c[3]*c[8]+2*z^4*c[2]^2*c[4]*c[8]-2*z^3*c[2]*c[3]*c[4]*c[8]+z^2*c[2]*c[4]^2*c[8]-z*c[3]*c[4]^2*c[8]+z^5*c[1]*c[2]*c[6]*c[8]+z^3*c[1]*c[4]*c[6]*c[8]-2*z^7*c[1]*c[2]*c[7]*c[8]+z^6*c[1]*c[3]*c[7]*c[8]-z^5*c[1]*c[4]*c[7]*c[8], c[4]^2*c[6]*c[7]-z^3*c[1]*c[6]^2*c[7]-z^3*c[3]*c[4]*c[7]^2+z^7*c[1]*c[7]^3+z*c[2]*c[3]*c[4]*c[8]-c[2]*c[4]^2*c[8]-z^7*c[3]*c[4]^2*c[8]+z^6*c[4]^3*c[8]+z^3*c[1]*c[2]*c[6]*c[8]-z^2*c[1]*c[3]*c[6]*c[8]+z*c[1]*c[4]*c[6]*c[8]-z^5*c[1]*c[2]*c[7]*c[8], c[4]^2*c[6]^2-z^3*c[1]*c[6]^3-z^5*c[1]*c[6]^2*c[7]+z^5*c[3]*c[4]*c[7]^2+z^4*c[4]^2*c[7]^2-z^7*c[1]*c[6]*c[7]^2+z*c[1]*c[7]^3-z^3*c[2]*c[3]*c[4]*c[8]-z*c[3]*c[4]^2*c[8]-2*c[4]^3*c[8]+z^4*c[1]*c[3]*c[6]*c[8]+3*z^3*c[1]*c[4]*c[6]*c[8]+z^7*c[1]*c[2]*c[7]*c[8]+z^5*c[1]*c[4]*c[7]*c[8]-z^6*c[1]^2*c[8]^2 ];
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
OBSEED := 2; OBEXP_HH2 := 3; OBEXP_KS := 1;
// ---- TWIST tail (stageTw_tail.m, 2026-11-22): first 141 lines = stageOb2_tail.m (point, Z, H = Hom + B + KS).
// stage-K job, like stageOb_tail.m; make_stageOb2.sh).  Lines up to OBPOINT are those of stageOb_tail.m.
// Setting: generic point R of a family F (Ft = K(t..) or F(t..), F = K(s)), specialised at random integers (nested).  Tangent space
// Z of X_3 at R (incl. Hom(R,R)), H = span(Hom(R,R) + B + KS) = tangent space of the image of F x GL(V)
// (KS = derivatives of the rows along t_j).  Extra directions: e_1..e_h, a basis of Z mod H.
// If h = 0 the family is a component (KS test).  For a direction v = x.e + k (k in H) the order-2 condition
// (stageOb_tail.m: sigma2 S3 + sigma S3(phi2) = - sigma1(v) S3(v), sigma1 linear in v) is quadratic:
//   ob(v) = ob(x.e) + 2 beta(k, x.e) + ob(k),  and ob(k) = 0 in the cokernel because every k in H is the tangent
// of a curve in the image of F x GL(V) (smooth source).  So for FIXED x the condition is LINEAR in
// (phi2, sigma2, y), k = sum y_j k_j:
//   sigma2_s S3 + sigma_s S3(phi2) + sum_j y_j (sigma1_s(e) S3(k_j) + sigma1_s(k_j) S3(e)) = - sigma1_s(e) S3(e).
// (sigma1 changed by a syzygy tau only adds tau S3(e), which is in the row space of S3 since e is tangent.)
// No solution for x = e (h = 1)  =>  every tangent direction outside H is obstructed at order 2, so the tangent
// cone of (X_3)_red at R is H: the image of F x GL(V) is open in (X_3)_red near R and the closure of F is an
// irreducible COMPONENT (F is MAXIMAL).  A solution only means "unobstructed to order 2" in direction e + k.
// h >= 2: tested at the basis directions and OB2RAND random combinations (verdict marked PARTIAL).
// Checks: ob(k) = 0 for random k in H (the vanishing used above); dim invariants at the point = generic.
if not assigned OBSEED then OBSEED := 1; end if;
if not assigned OBRANGE then OBRANGE := 50; end if;
tO := Realtime();
w2 := func< a, b | (a-1)*D + b >;
w3 := func< a, b, cc | ((a-1)*D + (b-1))*D + cc >;
SetSeed(OBSEED);
KSPRANGE := OBRANGE;
// specialisation, level by level, down to a field that is not a rational function field
function SpecVals(L)
    vs := [* *];
    while Type(L) eq FldFunRat do
        Append(~vs, [ BaseRing(L)!Random([1..OBRANGE]) : j in [1..Rank(L)] ]);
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
// S3(rows) and the quantities of stageKS_tail.m, over any field
function BuildS3(rows, L)
    S := ZeroMatrix(L, 2*NRel*D, D^3);
    row := 0;
    for i in [1..NRel] do for cc in [1..D] do
        row +:= 1;
        for a, b in [1..D] do if rows[i][w2(a, b)] ne 0 then S[row, w3(a, b, cc)] +:= rows[i][w2(a, b)]; end if; end for;
    end for; end for;
    for i in [1..NRel] do for a in [1..D] do
        row +:= 1;
        for b, cc in [1..D] do if rows[i][w2(b, cc)] ne 0 then S[row, w3(a, b, cc)] +:= rows[i][w2(b, cc)]; end if; end for;
    end for; end for;
    return S;
end function;
function TangentData(rows, L)
    S3 := BuildS3(rows, L);
    L3 := KernelMatrix(Transpose(S3));
    Syz := KernelMatrix(S3);
    nU := NRel * D^2;
    // tangent conditions: for each unit phi = e_u, sigma_s S3(e_u) . l = 0 for l in L3
    Mc := ZeroMatrix(L, nU, Nrows(Syz) * Nrows(L3));
    zr := [ [ L!0 : j in [1..D^2] ] : i in [1..NRel] ];
    for u in [1..nU] do
        ph := zr; i := (u - 1) div D^2 + 1; ph[i][(u - 1) mod D^2 + 1] := 1;
        P := Syz * BuildS3(ph, L) * Transpose(L3);
        for s in [1..Nrows(Syz)] do for l in [1..Nrows(L3)] do Mc[u, (s-1)*Nrows(L3) + l] := P[s, l]; end for; end for;
    end for;
    Zt := KernelMatrix(Mc);                       // rows = tangent vectors (incl. Hom(R,R))
    zero16 := [ L!0 : j in [1..D^2] ];
    HomRR := [ &cat[ k eq i select rows[j] else zero16 : k in [1..NRel] ] : i, j in [1..NRel] ];
    Bv := [];
    for p, q in [1..D] do
        phis := [];
        for i in [1..NRel] do
            ph := zero16;
            for a, b in [1..D] do
                cf := rows[i][w2(a, b)];
                if cf eq 0 then continue; end if;
                if a eq q then ph[w2(p, b)] +:= cf; end if;
                if b eq q then ph[w2(a, p)] +:= cf; end if;
            end for;
            Append(~phis, ph);
        end for;
        Append(~Bv, &cat phis);
    end for;
    rH := Rank(Matrix(L, HomRR)); rB := Rank(Matrix(L, HomRR cat Bv)) - rH;
    return S3, L3, Syz, Zt, HomRR, Bv, rH, rB;
end function;
// independent rows of Mg over Ft
sel := []; Msel := ZeroMatrix(Ft, 0, D^2);
for i in [1..NR] do
    M2 := VerticalJoin(Msel, Submatrix(Mg, i, 1, 1, D^2));
    if Rank(M2) gt #sel then Append(~sel, i); Msel := M2; end if;
    if #sel eq NRel then break; end if;
end for;
rrG := [ [ Msel[i, j] : j in [1..D^2] ] : i in [1..NRel] ];
function DerivS(x, j)
    num := Numerator(x); den := Denominator(x);
    dp := function(f)
        cs := Coefficients(f); ms := Monomials(f);
        return &+[ Parent(f) | Derivative(cs[k], j) * ms[k] : k in [1..#cs] ];
    end function;
    return (Ft!dp(num) * Ft!den - Ft!num * Ft!dp(den)) / Ft!den^2;
end function;
if Type(Ft) eq FldFunRat then derivs := [ func< x | Derivative(x, k) > : k in [1..Rank(Ft)] ]; else derivs := []; end if;
if Type(Ft) eq FldFunRat and m gt 0 and not (Ft cmpeq F) and Type(BaseRing(Ft)) eq FldFunRat and BaseRing(Ft) cmpeq F then
    derivs cat:= [ func< x | DerivS(x, j) > : j in [1..m] ];
end if;
rr := [ [ Spec(x) : x in r ] : r in rrG ];
KSv := [ [ Spec(dd(x)) : x in &cat rrG ] : dd in derivs ];
S3, L3, Syz, Zt, HomRR, Bv, rH, rB := TangentData(rr, KK);
dimZ := Nrows(Zt) - rH;
spec := Spec; nt := #derivs;
printf "OB2POINT %o dimA3=%o syz=%o dimZ=%o dimB=%o homRR=%o HH2=%o (expected HH2=%o KSrank=%o) (%.1os)\n",
    label, Nrows(L3), Nrows(Syz), dimZ, rB, rH, dimZ - rB, OBEXP_HH2, OBEXP_KS, Realtime(tO);
if Nrows(L3) ne 20 or dimZ - rB ne OBEXP_HH2 then
    printf "OB2VERDICT %o BAD_POINT (invariants jump at the specialisation; change OBSEED)\n", label; quit;
end if;
if not assigned OB2RAND then OB2RAND := 4; end if;
nU := NRel * D^2; ns := Nrows(Syz); nr := Nrows(S3); nc := Ncols(S3);
toRows := func< v | [ [ v[(i-1)*D^2 + j] : j in [1..D^2] ] : i in [1..NRel] ] >;
// KS directions at the point (derivatives over Ft, specialised)
Hl := HomRR cat Bv cat KSv;
HM := Matrix(KK, Hl); rHM := Rank(HM);
ZM := Matrix(KK, Nrows(Zt), nU, [ Eltseq(Zt[i]) : i in [1..Nrows(Zt)] ]);
assert Rank(VerticalJoin(ZM, HM)) eq Nrows(Zt);                 // H inside Z
// basis of H (independent rows) and extra directions (rows of Zt completing H)
Hb := []; Mb := ZeroMatrix(KK, 0, nU);
for v in Hl do M2 := VerticalJoin(Mb, Matrix(KK, 1, nU, v)); if Rank(M2) gt #Hb then Append(~Hb, v); Mb := M2; end if; end for;
ext := []; Me := Mb;
for i in [1..Nrows(Zt)] do
    M2 := VerticalJoin(Me, Matrix(KK, 1, nU, Eltseq(Zt[i])));
    if Rank(M2) gt Rank(Me) then Append(~ext, Eltseq(Zt[i])); Me := M2; end if;
end for;
h := #ext;
printf "OB2DIMS %o dimZ=%o dimB=%o KSrank=%o HH2=%o extra=%o (dim H incl Hom=%o)\n", label, dimZ, rB, rHM - rH - rB, dimZ - rB, h, #Hb;
if rHM - rH - rB ne OBEXP_KS then printf "OB2VERDICT %o BAD_POINT (KS rank %o at the point, expected %o)\n", label, rHM - rH - rB, OBEXP_KS; quit; end if;
// Twist directions.  Der(A)_0 = { X in gl(V) : (X(x)1 + 1(x)X) R in R } at the point.  For X in Der, the Zhang twist
// of A by exp(tX) has relations (1(x)exp(-tX)) R, a curve in X_3 (twisting preserves the Hilbert series), with
// tangent -(1(x)X) R at t = 0.  If Hom + B + KS + {(1(x)X)R} spans Z (incl. Hom), the image of
// F x GL(V) x (twists) has dimension >= dim Z at R, hence its closure is an irreducible COMPONENT
// (the family is maximal UP TO TWIST).  Der at the point is compared with the generic dimension (cc_lie_gen).
Qa := KernelMatrix(Transpose(Matrix(KK, rr)));            // annihilator of R in (V(x)V)^*
nQ := Nrows(Qa);
Lv := []; Tv := [];                                        // (X(x)1 + 1(x)X)R and (1(x)X)R for X = E_pq
for p, q in [1..D] do
    phL := []; phT := [];
    for i in [1..NRel] do
        a1 := [ KK!0 : j in [1..D^2] ]; a2 := a1;
        for a, b in [1..D] do
            cf := rr[i][w2(a, b)];
            if cf eq 0 then continue; end if;
            if a eq q then a1[w2(p, b)] +:= cf; end if;
            if b eq q then a2[w2(a, p)] +:= cf; end if;
        end for;
        Append(~phL, [ a1[j] + a2[j] : j in [1..D^2] ]); Append(~phT, a2);
    end for;
    Append(~Lv, phL); Append(~Tv, phT);
end for;
DerM := Matrix(KK, D^2, NRel * nQ, [ &cat[ Eltseq(Qa * Matrix(KK, D^2, 1, Lv[k][i])) : i in [1..NRel] ] : k in [1..D^2] ]);
Der := KernelMatrix(DerM);
printf "TWDER %o dim Der(A)_0 at the point = %o\n", label, Nrows(Der);
TwV := [];
for k in [1..Nrows(Der)] do
    X := Matrix(KK, D, D, Eltseq(Der[k]));                 // X[p,q] = coefficient of E_pq
    nil := IsZero(X^D); ss := IsZero(X - ScalarMatrix(KK, D, Trace(X)/D));
    tv := &cat[ [ &+[ KK | Der[k][(p-1)*D + q] * Tv[(p-1)*D + q][i][j] : p, q in [1..D] ] : j in [1..D^2] ] : i in [1..NRel] ];
    inZ := Rank(VerticalJoin(ZM, Matrix(KK, 1, nU, tv))) eq Rank(ZM);
    inH := Rank(VerticalJoin(HM, Matrix(KK, 1, nU, tv))) eq rHM;
    mp := MinimalPolynomial(X);
    printf "TWX %o X%o = %o  minpoly %o  nilpotent %o scalar %o | twist tangent in Z: %o, in H: %o\n", label, k, Eltseq(X), mp, nil, ss, inZ, inH;
    assert inZ;
    Append(~TwV, tv);
end for;
rT := Rank(Matrix(KK, Hl cat TwV));
newT := rT - rHM;
printf "TWDIMS %o dimZ(incl Hom)=%o dimH=%o dim(H + twists)=%o new twist directions %o, extra left %o\n", label, Rank(ZM), rHM, rT, newT, Rank(ZM) - rT;
if rT eq Rank(ZM) then
    printf "TWVERDICT %o COMPONENT_UP_TO_TWIST (H + twist directions = Z: the twists of the family form a component)\n", label;
else
    printf "TWVERDICT %o NOT_EXPLAINED (%o extra direction(s) beyond the twists)\n", label, Rank(ZM) - rT;
end if;
quit;
