load "SolvePipeline.m";
DoHilbert := false;
D := 4; NR := 16; NRel := 6;
StratumId := 110; Combo := "2220"; CompId := 6;
N := 8; E := [5, 5, 7, 1]; P := []; NC := 17;
Words := [[3, 4, 3, 4],[3, 3, 4, 4],[2, 4, 4, 4],[2, 2, 3, 3],[2, 2, 2, 4],[1, 4, 4, 4],[1, 2, 3, 3],[1, 3, 2, 3],[1, 3, 3, 2],[1, 2, 2, 4],[1, 2, 4, 2],[1, 4, 2, 2],[1, 1, 3, 3],[1, 1, 2, 4],[1, 1, 4, 2],[1, 2, 1, 4],[1, 1, 1, 4]];
Entries := [<12,15,1,[0, 0, 0, 0]>,<15,12,1,[0, 0, 0, 1]>,<12,12,2,[0, 0, 0, 0]>,<16,11,2,[0, 0, 0, 1]>,<15,15,2,[0, 0, 0, 2]>,<11,16,2,[0, 0, 1, 2]>,<8,16,3,[0, 0, 0, 0]>,<16,8,3,[0, 0, 0, 1]>,<16,14,3,[0, 0, 0, 2]>,<14,16,3,[0, 0, 0, 3]>,<7,7,4,[0, 0, 0, 0]>,<11,6,4,[0, 0, 1, 0]>,<10,10,4,[0, 0, 2, 0]>,<6,11,4,[0, 1, 2, 0]>,<8,6,5,[0, 0, 0, 0]>,<14,6,5,[0, 0, 0, 1]>,<6,14,5,[0, 1, 0, 1]>,<6,8,5,[0, 2, 0, 1]>,<4,16,6,[0, 0, 0, 0]>,<16,4,6,[0, 0, 0, 1]>,<16,13,6,[0, 0, 0, 2]>,<13,16,6,[0, 0, 0, 3]>,<3,7,7,[0, 0, 0, 0]>,<11,2,7,[0, 0, 1, 0]>,<10,9,7,[0, 0, 2, 0]>,<5,11,7,[0, 1, 2, 0]>,<3,10,8,[0, 0, 0, 0]>,<10,3,8,[0, 0, 1, 0]>,<7,9,8,[0, 1, 1, 0]>,<9,7,8,[0, 1, 2, 0]>,<2,11,9,[0, 0, 0, 0]>,<7,3,9,[0, 1, 0, 0]>,<11,5,9,[0, 1, 1, 0]>,<9,10,9,[0, 1, 2, 0]>,<4,6,10,[0, 0, 0, 0]>,<14,2,10,[0, 0, 0, 1]>,<6,13,10,[0, 1, 0, 1]>,<5,8,10,[0, 2, 0, 1]>,<2,8,11,[0, 0, 0, 0]>,<8,2,11,[0, 1, 0, 0]>,<14,5,11,[0, 1, 0, 1]>,<5,14,11,[0, 2, 0, 1]>,<2,14,12,[0, 0, 0, 0]>,<6,4,12,[0, 1, 0, 0]>,<8,5,12,[0, 2, 0, 0]>,<13,6,12,[0, 2, 0, 1]>,<3,3,13,[0, 0, 0, 0]>,<11,1,13,[0, 0, 1, 0]>,<9,9,13,[0, 0, 2, 0]>,<1,11,13,[1, 0, 2, 0]>,<4,2,14,[0, 0, 0, 0]>,<14,1,14,[0, 0, 0, 1]>,<5,13,14,[0, 1, 0, 1]>,<1,8,14,[1, 1, 0, 1]>,<2,4,15,[0, 0, 0, 0]>,<8,1,15,[0, 1, 0, 0]>,<13,5,15,[0, 1, 0, 1]>,<1,14,15,[1, 1, 0, 1]>,<4,5,16,[0, 0, 0, 0]>,<13,2,16,[0, 0, 0, 1]>,<2,13,16,[1, 0, 0, 1]>,<5,4,16,[1, 1, 0, 1]>,<4,1,17,[0, 0, 0, 0]>,<13,1,17,[0, 0, 0, 1]>,<1,13,17,[1, 0, 0, 1]>,<1,4,17,[2, 0, 0, 1]>];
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
Gens := [ R | c[6], c[3], c[2], c[1], c[14]*c[15]-z^3*c[16]^2+z^3*c[10]*c[17]-2*c[11]*c[17]-z*c[12]*c[17], c[12]*c[14]+z^3*c[10]*c[15]-c[11]*c[15]-z*c[12]*c[15]-z^3*c[11]*c[16]-c[12]*c[16], c[10]*c[14]+z*c[11]*c[14]+z^2*c[11]*c[15]+z^3*c[12]*c[15]-c[10]*c[16]+z^2*c[12]*c[16], c[10]*c[13]+2*z*c[11]*c[13]+z^2*c[12]*c[13]-z*c[9]*c[14]-z*c[7]*c[15]-c[7]*c[16]+z*c[9]*c[16], c[11]^2-c[10]*c[12]+z^2*c[5]*c[14]-z^3*c[5]*c[15]-2*z^2*c[5]*c[16], c[9]*c[10]-c[7]*c[11]+z*c[9]*c[11]-z*c[7]*c[12]+z^3*c[4]*c[14]+c[4]*c[15]-2*z^3*c[4]*c[16], c[8]^2-c[7]*c[9]+z^3*c[4]*c[13], c[11]*c[15]*c[16]+z*c[12]*c[15]*c[16]+z^2*c[10]*c[16]^2+z^3*c[11]*c[16]^2-z^2*c[10]^2*c[17]-2*z^3*c[10]*c[11]*c[17]+2*c[10]*c[12]*c[17]+2*z*c[11]*c[12]*c[17]+z^2*c[12]^2*c[17]-z^2*c[5]*c[14]*c[17]+z^3*c[5]*c[15]*c[17]+2*z^2*c[5]*c[16]*c[17], c[10]*c[15]*c[16]+z*c[12]*c[16]^2-c[10]*c[11]*c[17]-z*c[10]*c[12]*c[17]-z^2*c[11]*c[12]*c[17]-z^3*c[12]^2*c[17]+z^3*c[5]*c[14]*c[17]-z^3*c[5]*c[16]*c[17], c[11]*c[13]*c[16]+z*c[12]*c[13]*c[16]-c[9]*c[14]*c[16]+z^3*c[7]*c[16]^2-z^3*c[7]*c[10]*c[17]+c[7]*c[11]*c[17]+z*c[7]*c[12]*c[17]+z^2*c[9]*c[12]*c[17]-c[4]*c[15]*c[17]+z^3*c[4]*c[16]*c[17], c[11]*c[15]^2+z*c[12]*c[15]^2+c[12]*c[15]*c[16]+z*c[10]*c[16]^2+z^2*c[11]*c[16]^2-z^3*c[12]*c[16]^2-z*c[10]^2*c[17]-2*z^2*c[10]*c[11]*c[17]-2*z^3*c[10]*c[12]*c[17]-z*c[12]^2*c[17]-z*c[5]*c[14]*c[17]+2*z^2*c[5]*c[15]*c[17]+3*z*c[5]*c[16]*c[17], c[10]*c[15]^2+z*c[12]*c[15]*c[16]-c[10]*c[12]*c[17]+z^2*c[12]^2*c[17]-z^3*c[5]*c[15]*c[17]-z^2*c[5]*c[16]*c[17], c[12]*c[13]*c[15]-z^3*c[7]*c[15]^2-z^3*c[12]*c[13]*c[16]+z^2*c[7]*c[15]*c[16]+z^3*c[9]*c[15]*c[16]-z^2*c[9]*c[16]^2+2*z^3*c[7]*c[12]*c[17]-2*c[9]*c[12]*c[17]-z^2*c[4]*c[15]*c[17]-z*c[4]*c[16]*c[17], c[11]*c[13]*c[15]-c[7]*c[15]^2-c[12]*c[13]*c[16]+c[9]*c[15]*c[16]-c[9]*c[11]*c[17]+c[7]*c[12]*c[17], c[10]*c[12]*c[15]+z^2*c[12]^2*c[15]-z^3*c[5]*c[15]^2-c[11]*c[12]*c[16]+z*c[12]^2*c[16]+z*c[5]*c[16]^2-z*c[5]*c[10]*c[17]-z^2*c[5]*c[11]*c[17], c[10]*c[11]*c[15]+z^2*c[11]*c[12]*c[15]-c[5]*c[15]^2-c[10]*c[12]*c[16]+z*c[11]*c[12]*c[16]-z^2*c[5]*c[16]^2-z^3*c[5]*c[11]*c[17]+c[5]*c[12]*c[17], c[9]*c[11]*c[15]-c[7]*c[12]*c[15]-z^2*c[5]*c[13]*c[15]-z^3*c[4]*c[15]^2+z^3*c[9]*c[11]*c[16]-z^3*c[7]*c[12]*c[16]-z*c[5]*c[13]*c[16]-z^2*c[4]*c[15]*c[16]+2*z*c[5]*c[7]*c[17]+2*z^2*c[5]*c[9]*c[17]+2*z^2*c[4]*c[11]*c[17]+2*z^3*c[4]*c[12]*c[17], c[7]*c[11]*c[15]+z^2*c[9]*c[12]*c[15]-z^3*c[5]*c[13]*c[15]-c[4]*c[15]^2-c[9]*c[11]*c[16]+z*c[9]*c[12]*c[16]-z^2*c[5]*c[13]*c[16]+z^3*c[4]*c[15]*c[16]+z^2*c[5]*c[7]*c[17]+z^3*c[5]*c[9]*c[17], c[10]^2*c[15]+c[12]^2*c[15]-z*c[5]*c[15]^2-c[10]*c[11]*c[16]+z*c[10]*c[12]*c[16]+z^2*c[11]*c[12]*c[16]-z^3*c[12]^2*c[16]+z^3*c[5]*c[14]*c[16]-c[5]*c[15]*c[16]-z^3*c[5]*c[16]^2+z^3*c[5]*c[10]*c[17]-2*c[5]*c[11]*c[17]-z*c[5]*c[12]*c[17], c[7]*c[10]*c[15]+z^2*c[7]*c[12]*c[15]-c[5]*c[13]*c[15]-c[7]*c[11]*c[16]+z*c[9]*c[11]*c[16]+z^3*c[5]*c[13]*c[16]+z^3*c[4]*c[14]*c[16]-z^3*c[4]*c[16]^2-z^3*c[5]*c[7]*c[17]+c[5]*c[9]*c[17], c[11]*c[13]*c[14]-c[9]*c[14]^2+z*c[12]*c[13]*c[16]+z^3*c[7]*c[14]*c[16]-c[9]*c[14]*c[16]+c[7]*c[15]*c[16]+z^3*c[7]*c[16]^2-c[9]*c[16]^2-2*z^3*c[7]*c[10]*c[17]+2*c[7]*c[11]*c[17]-z*c[9]*c[11]*c[17]+3*z*c[7]*c[12]*c[17]+2*z^2*c[9]*c[12]*c[17]-z^3*c[4]*c[14]*c[17]-3*c[4]*c[15]*c[17]+4*z^3*c[4]*c[16]*c[17], c[9]*c[11]*c[14]+z^2*c[5]*c[13]*c[14]+z^2*c[9]*c[12]*c[15]-c[4]*c[15]^2+c[9]*c[11]*c[16]-2*c[7]*c[12]*c[16]+z*c[9]*c[12]*c[16]-z^2*c[5]*c[13]*c[16]+z^2*c[4]*c[14]*c[16]-2*z^2*c[4]*c[16]^2-2*z^2*c[5]*c[7]*c[17]-2*z^3*c[5]*c[9]*c[17]+z^2*c[4]*c[10]*c[17]+c[4]*c[12]*c[17], c[7]*c[11]*c[14]-z^3*c[4]*c[14]^2+z^2*c[7]*c[12]*c[15]-c[5]*c[13]*c[15]-c[7]*c[11]*c[16]+2*z*c[9]*c[11]*c[16]-z*c[7]*c[12]*c[16]+z^3*c[5]*c[13]*c[16]+2*z^3*c[4]*c[14]*c[16]+c[4]*c[15]*c[16]-2*z^3*c[4]*c[16]^2-2*z^3*c[5]*c[7]*c[17]+2*c[5]*c[9]*c[17]+z^3*c[4]*c[10]*c[17]+z*c[4]*c[12]*c[17], c[5]*c[7]*c[14]+z*c[4]*c[11]*c[14]+z^2*c[5]*c[9]*c[15]+z^3*c[4]*c[12]*c[15]-c[5]*c[7]*c[16]+z*c[5]*c[9]*c[16]-z*c[4]*c[11]*c[16]+z^2*c[4]*c[12]*c[16], c[12]^2*c[13]-c[9]*c[12]*c[15]-z*c[5]*c[13]*c[15]-z^2*c[4]*c[15]^2+z*c[5]*c[9]*c[17]+z^2*c[4]*c[12]*c[17], c[11]*c[12]*c[13]-c[7]*c[12]*c[15]-z*c[5]*c[13]*c[16]-z^2*c[4]*c[15]*c[16]+z*c[5]*c[7]*c[17]+z^2*c[4]*c[11]*c[17], c[7]*c[12]*c[13]+z*c[9]*c[12]*c[13]-z^3*c[7]^2*c[15]-c[7]*c[9]*c[15]+2*z^3*c[4]*c[13]*c[15]+z^3*c[7]*c[9]*c[16]+c[9]^2*c[16]+2*z^2*c[4]*c[13]*c[16]-z^2*c[4]*c[7]*c[17]-z^3*c[4]*c[9]*c[17], c[7]*c[11]*c[13]+z*c[9]*c[11]*c[13]-z*c[9]^2*c[14]-z^3*c[4]*c[13]*c[14]-c[7]^2*c[15]+c[4]*c[13]*c[15]+z^3*c[4]*c[7]*c[17]-c[4]*c[9]*c[17], c[5]*c[11]*c[13]+z*c[5]*c[12]*c[13]-c[5]*c[9]*c[14]-z*c[5]*c[9]*c[15]-c[4]*c[10]*c[15]-z^2*c[4]*c[12]*c[15]+c[4]*c[11]*c[16]-z*c[4]*c[12]*c[16], c[9]*c[11]*c[12]-c[7]*c[12]^2+z*c[5]*c[7]*c[15]+z^2*c[4]*c[11]*c[15]-z*c[5]*c[9]*c[16]-z^2*c[4]*c[12]*c[16], c[7]*c[9]*c[11]-z*c[9]^2*c[11]-c[7]^2*c[12]+z*c[7]*c[9]*c[12]-z^2*c[5]*c[7]*c[13]-z^3*c[5]*c[9]*c[13]-2*z^3*c[4]*c[11]*c[13]+2*c[4]*c[12]*c[13]+z^3*c[4]*c[7]*c[15]-c[4]*c[9]*c[15], c[10]*c[12]*c[16]^2-z*c[11]*c[12]*c[16]^2+z^2*c[12]^2*c[16]^2-2*z^3*c[5]*c[15]*c[16]^2+2*z^2*c[5]*c[16]^3-c[10]^2*c[12]*c[17]-2*z^2*c[10]*c[12]^2*c[17]+c[12]^3*c[17]+z^3*c[5]*c[10]*c[15]*c[17]-z*c[5]*c[12]*c[15]*c[17]-2*z^2*c[5]*c[10]*c[16]*c[17]-z^3*c[5]*c[11]*c[16]*c[17]+3*c[5]*c[12]*c[16]*c[17]+z^2*c[5]^2*c[17]^2, c[10]*c[11]*c[16]^2+z^3*c[12]^2*c[16]^2-z^3*c[5]*c[14]*c[16]^2+c[5]*c[15]*c[16]^2-c[10]^2*c[11]*c[17]-z*c[10]^2*c[12]*c[17]-2*z^2*c[10]*c[11]*c[12]*c[17]-2*z^3*c[10]*c[12]^2*c[17]+c[11]*c[12]^2*c[17]+z*c[12]^3*c[17]+c[5]*c[11]*c[14]*c[17]-c[5]*c[10]*c[15]*c[17]+2*c[5]*c[11]*c[16]*c[17]+2*z*c[5]*c[12]*c[16]*c[17], c[7]*c[11]*c[16]^2-z*c[9]*c[11]*c[16]^2+z^2*c[9]*c[12]*c[16]^2-z^3*c[5]*c[13]*c[16]^2-z^3*c[4]*c[14]*c[16]^2-2*c[4]*c[15]*c[16]^2-c[7]*c[10]*c[11]*c[17]-2*z^2*c[7]*c[11]*c[12]*c[17]+c[9]*c[12]^2*c[17]-z*c[5]*c[12]*c[13]*c[17]+c[4]*c[11]*c[14]*c[17]+c[5]*c[7]*c[15]*c[17]+z*c[5]*c[9]*c[15]*c[17]+2*z^2*c[4]*c[12]*c[15]*c[17]+z^3*c[5]*c[7]*c[16]*c[17]+z^3*c[4]*c[10]*c[16]*c[17]-z^3*c[4]*c[5]*c[17]^2, c[10]^2*c[16]^2+z^3*c[11]*c[12]*c[16]^2-c[5]*c[14]*c[16]^2-z*c[5]*c[15]*c[16]^2-c[10]^3*c[17]-z*c[10]^2*c[11]*c[17]-2*z^2*c[10]^2*c[12]*c[17]-2*z^3*c[10]*c[11]*c[12]*c[17]+c[10]*c[12]^2*c[17]+z*c[11]*c[12]^2*c[17]+z*c[5]*c[10]*c[15]*c[17]+z^3*c[5]*c[12]*c[15]*c[17]+2*c[5]*c[10]*c[16]*c[17]+z*c[5]*c[11]*c[16]*c[17]+z^2*c[5]*c[12]*c[16]*c[17], c[7]*c[10]*c[16]^2+z^3*c[9]*c[12]*c[16]^2-c[4]*c[14]*c[16]^2-z*c[4]*c[15]*c[16]^2-c[7]*c[10]^2*c[17]-z*c[7]*c[10]*c[11]*c[17]-2*z^2*c[7]*c[10]*c[12]*c[17]-2*z^3*c[7]*c[11]*c[12]*c[17]+c[7]*c[12]^2*c[17]+z*c[9]*c[12]^2*c[17]+z*c[5]*c[7]*c[15]*c[17]+z^3*c[4]*c[12]*c[15]*c[17]+c[5]*c[7]*c[16]*c[17]+c[4]*c[10]*c[16]*c[17]+z*c[4]*c[11]*c[16]*c[17]+z^2*c[4]*c[12]*c[16]*c[17], c[12]^2*c[15]*c[16]-z*c[5]*c[15]^2*c[16]+z^2*c[11]*c[12]*c[16]^2-z^3*c[5]*c[16]^3-z^2*c[10]*c[11]*c[12]*c[17]-z^3*c[10]*c[12]^2*c[17]+c[11]*c[12]^2*c[17]+z*c[12]^3*c[17]-c[5]*c[10]*c[15]*c[17]-z*c[5]*c[11]*c[15]*c[17]-z^2*c[5]*c[12]*c[15]*c[17]+z^3*c[5]*c[10]*c[16]*c[17], c[9]*c[12]*c[15]*c[16]+z^2*c[4]*c[15]^2*c[16]+z^2*c[7]*c[12]*c[16]^2-c[4]*c[16]^3-z^2*c[7]*c[10]*c[12]*c[17]-z^3*c[7]*c[11]*c[12]*c[17]+c[7]*c[12]^2*c[17]+z*c[9]*c[12]^2*c[17]+z^3*c[4]*c[12]*c[15]*c[17]+c[4]*c[10]*c[16]*c[17]+z*c[4]*c[11]*c[16]*c[17]+z^2*c[4]*c[12]*c[16]*c[17], c[7]*c[12]*c[15]*c[16]+z^2*c[5]*c[13]*c[15]*c[16]+z^3*c[7]*c[12]*c[16]^2+c[9]*c[12]*c[16]^2+2*z^2*c[4]*c[15]*c[16]^2-z*c[4]*c[16]^3-z^3*c[7]*c[10]*c[12]*c[17]-c[7]*c[11]*c[12]*c[17]+z*c[7]*c[12]^2*c[17]-z^2*c[9]*c[12]^2*c[17]+z^3*c[5]*c[12]*c[13]*c[17]-z^2*c[5]*c[7]*c[15]*c[17]+c[4]*c[12]*c[15]*c[17]+z*c[4]*c[10]*c[16]*c[17]-z^2*c[4]*c[11]*c[16]*c[17]+z^3*c[4]*c[12]*c[16]*c[17]-z*c[4]*c[5]*c[17]^2, c[5]*c[9]*c[15]*c[16]+z*c[4]*c[12]*c[15]*c[16]+z^2*c[5]*c[7]*c[16]^2+z^3*c[4]*c[11]*c[16]^2-z^2*c[5]*c[7]*c[10]*c[17]-z^3*c[5]*c[7]*c[11]*c[17]-z^3*c[4]*c[10]*c[11]*c[17]+c[5]*c[7]*c[12]*c[17]+z*c[5]*c[9]*c[12]*c[17]+c[4]*c[10]*c[12]*c[17]+z*c[4]*c[11]*c[12]*c[17]+z^2*c[4]*c[12]^2*c[17]-z^2*c[4]*c[5]*c[14]*c[17]+z^3*c[4]*c[5]*c[15]*c[17]+2*z^2*c[4]*c[5]*c[16]*c[17], c[7]*c[9]*c[14]*c[16]-z^3*c[4]*c[13]*c[14]*c[16]-z*c[7]*c[9]*c[15]*c[16]-c[4]*c[13]*c[15]*c[16]-z^3*c[7]^2*c[16]^2+z*c[9]^2*c[16]^2+2*z^3*c[4]*c[13]*c[16]^2+z^3*c[7]^2*c[10]*c[17]-2*c[7]^2*c[11]*c[17]-2*z*c[7]^2*c[12]*c[17]-2*z^2*c[7]*c[9]*c[12]*c[17]-z^3*c[9]^2*c[12]*c[17]+z^3*c[4]*c[7]*c[14]*c[17]+2*c[4]*c[7]*c[15]*c[17]+z*c[4]*c[9]*c[15]*c[17]-3*z^3*c[4]*c[7]*c[16]*c[17]+c[4]*c[9]*c[16]*c[17], c[9]*c[12]*c[13]*c[16]-(1/3)*z*c[5]*c[13]^2*c[16]+(1/3)*z^3*c[9]^2*c[14]*c[16]-(1/3)*z^2*c[7]^2*c[15]*c[16]+z^2*c[4]*c[13]*c[15]*c[16]+(2/3)*z^2*c[7]*c[9]*c[16]^2-(1/3)*z^2*c[7]^2*c[11]*c[17]+(1/3)*c[9]^2*c[11]*c[17]-z^3*c[7]^2*c[12]*c[17]+z*c[9]^2*c[12]*c[17]+(2/3)*z*c[5]*c[7]*c[13]*c[17]+(1/3)*z^2*c[5]*c[9]*c[13]*c[17]+(2/3)*z^2*c[4]*c[11]*c[13]*c[17]+z^3*c[4]*c[12]*c[13]*c[17]-(1/3)*z*c[4]*c[7]*c[14]*c[17]+(2/3)*z^3*c[4]*c[9]*c[15]*c[17]+z*c[4]*c[7]*c[16]*c[17]-(1/3)*z*c[4]^2*c[17]^2, c[5]*c[12]*c[13]*c[16]-z^3*c[5]*c[7]*c[15]*c[16]+2*z^2*c[5]*c[7]*c[16]^2-z^3*c[5]*c[9]*c[16]^2-z^2*c[4]*c[10]*c[16]^2+z^3*c[4]*c[11]*c[16]^2+c[4]*c[12]*c[16]^2-2*z^2*c[5]*c[7]*c[10]*c[17]+z^2*c[4]*c[10]^2*c[17]+c[5]*c[9]*c[11]*c[17]+c[5]*c[7]*c[12]*c[17]-2*c[4]*c[10]*c[12]*c[17]-z^2*c[4]*c[12]^2*c[17]+z^2*c[5]^2*c[13]*c[17]+z^2*c[4]*c[5]*c[14]*c[17]-2*z^2*c[4]*c[5]*c[16]*c[17], c[12]^2*c[15]^2-z*c[5]*c[15]^3+c[5]*c[15]^2*c[16]+z*c[11]*c[12]*c[16]^2-z^2*c[12]^2*c[16]^2+z^3*c[5]*c[15]*c[16]^2-z^2*c[5]*c[16]^3-z*c[10]*c[11]*c[12]*c[17]-z^3*c[11]*c[12]^2*c[17]-2*c[12]^3*c[17]-c[5]*c[11]*c[15]*c[17]+3*z*c[5]*c[12]*c[15]*c[17]+z^2*c[5]*c[10]*c[16]*c[17]-c[5]*c[12]*c[16]*c[17]-z^2*c[5]^2*c[17]^2, c[9]*c[12]*c[15]^2+z^2*c[4]*c[15]^3+c[5]*c[13]*c[15]*c[16]+z*c[7]*c[12]*c[16]^2-z^2*c[9]*c[12]*c[16]^2+c[4]*c[15]*c[16]^2+z^3*c[4]*c[16]^3-z*c[7]*c[10]*c[12]*c[17]-z^3*c[7]*c[12]^2*c[17]-2*c[9]*c[12]^2*c[17]+z*c[5]*c[12]*c[13]*c[17]-c[5]*c[7]*c[15]*c[17]-2*z^2*c[4]*c[12]*c[15]*c[17]-z^3*c[4]*c[10]*c[16]*c[17]+z*c[4]*c[12]*c[16]*c[17]+z^3*c[4]*c[5]*c[17]^2, c[7]*c[12]*c[15]^2+z^2*c[5]*c[13]*c[15]^2+z*c[5]*c[13]*c[15]*c[16]+z^2*c[4]*c[15]^2*c[16]-z^3*c[9]*c[12]*c[16]^2+z*c[4]*c[15]*c[16]^2+z^3*c[7]*c[11]*c[12]*c[17]-2*c[7]*c[12]^2*c[17]-z*c[9]*c[12]^2*c[17]-z^2*c[5]*c[9]*c[15]*c[17]-z^3*c[4]*c[12]*c[15]*c[17]-z*c[5]*c[9]*c[16]*c[17]-z*c[4]*c[11]*c[16]*c[17]-2*z^2*c[4]*c[12]*c[16]*c[17], c[7]*c[9]*c[15]^2-z^3*c[4]*c[13]*c[15]^2+z^2*c[7]^2*c[15]*c[16]-c[9]^2*c[15]*c[16]-2*z^2*c[4]*c[13]*c[15]*c[16]-z^2*c[7]*c[9]*c[16]^2-z*c[4]*c[13]*c[16]^2+z^3*c[7]^2*c[12]*c[17]-2*c[7]*c[9]*c[12]*c[17]-z*c[9]^2*c[12]*c[17], c[5]*c[9]*c[15]^2+z*c[4]*c[12]*c[15]^2+z^2*c[5]*c[7]*c[15]*c[16]+c[4]*c[12]*c[15]*c[16]+z*c[4]*c[10]*c[16]^2+z^2*c[4]*c[11]*c[16]^2-z*c[4]*c[10]^2*c[17]-z^2*c[5]*c[7]*c[11]*c[17]-2*z^2*c[4]*c[10]*c[11]*c[17]-c[5]*c[9]*c[12]*c[17]-3*z^3*c[4]*c[10]*c[12]*c[17]+2*c[4]*c[11]*c[12]*c[17]-2*z*c[4]*c[5]*c[14]*c[17]+2*z^2*c[4]*c[5]*c[15]*c[17]+4*z*c[4]*c[5]*c[16]*c[17], c[5]*c[13]^2*c[15]+z*c[7]^2*c[15]^2-z^3*c[5]*c[13]^2*c[16]-z*c[9]^2*c[14]*c[16]-2*c[7]^2*c[15]*c[16]+z*c[7]*c[9]*c[15]*c[16]+3*c[4]*c[13]*c[15]*c[16]+c[7]*c[9]*c[16]^2-2*z*c[9]^2*c[16]^2-3*z^3*c[4]*c[13]*c[16]^2+c[7]^2*c[11]*c[17]+z^2*c[9]^2*c[11]*c[17]+2*z^3*c[9]^2*c[12]*c[17]+2*z^3*c[5]*c[7]*c[13]*c[17]-2*c[5]*c[9]*c[13]*c[17]-2*c[4]*c[11]*c[13]*c[17]-2*z*c[4]*c[12]*c[13]*c[17]-z^3*c[4]*c[7]*c[14]*c[17]-z*c[4]*c[9]*c[15]*c[17]+3*z^3*c[4]*c[7]*c[16]*c[17]-3*c[4]*c[9]*c[16]*c[17], c[5]*c[9]*c[13]*c[15]-c[4]*c[7]*c[15]^2+z^2*c[5]*c[7]*c[13]*c[16]+z^3*c[4]*c[9]*c[14]*c[16]-z^3*c[4]*c[7]*c[15]*c[16]+c[4]*c[9]*c[15]*c[16]+z^2*c[4]*c[7]*c[16]^2+z^3*c[4]*c[9]*c[16]^2-z^2*c[5]*c[7]^2*c[17]-c[5]*c[9]^2*c[17]-z^2*c[4]*c[7]*c[10]*c[17]-2*z^3*c[4]*c[7]*c[11]*c[17]+3*c[4]*c[7]*c[12]*c[17]+2*z*c[4]*c[9]*c[12]*c[17]+2*z^3*c[4]^2*c[15]*c[17]+2*z^2*c[4]^2*c[16]*c[17], c[7]^2*c[12]*c[15]+z^2*c[9]^2*c[12]*c[15]+z^2*c[5]*c[7]*c[13]*c[15]-c[4]*c[9]*c[15]^2-c[7]*c[9]*c[12]*c[16]+z*c[9]^2*c[12]*c[16]+z*c[5]*c[7]*c[13]*c[16]+z^2*c[4]*c[9]*c[14]*c[16]+z^2*c[4]*c[7]*c[15]*c[16]+z^3*c[4]*c[9]*c[15]*c[16]+z*c[4]*c[7]*c[16]^2-z^2*c[4]*c[9]*c[16]^2-z*c[5]*c[7]^2*c[17]-z^2*c[5]*c[7]*c[9]*c[17]-z*c[4]*c[7]*c[10]*c[17]-2*z^2*c[4]*c[7]*c[11]*c[17]-z^3*c[4]*c[7]*c[12]*c[17], c[7]*c[9]*c[14]^2-z^3*c[4]*c[13]*c[14]^2-z^3*c[7]^2*c[14]*c[16]+z*c[9]^2*c[14]*c[16]+2*z^3*c[4]*c[13]*c[14]*c[16]+c[7]*c[9]*c[16]^2-z^3*c[4]*c[13]*c[16]^2+z^3*c[7]^2*c[10]*c[17]-2*c[7]^2*c[11]*c[17]+2*z^2*c[9]^2*c[11]*c[17]-z*c[7]^2*c[12]*c[17]-2*z^2*c[7]*c[9]*c[12]*c[17]+z^3*c[5]*c[7]*c[13]*c[17]-c[5]*c[9]*c[13]*c[17]-2*c[4]*c[11]*c[13]*c[17]-2*z*c[4]*c[12]*c[13]*c[17]+2*z^3*c[4]*c[7]*c[14]*c[17]-c[4]*c[9]*c[14]*c[17]+3*c[4]*c[7]*c[15]*c[17]+2*z*c[4]*c[9]*c[15]*c[17]-4*z^3*c[4]*c[7]*c[16]*c[17]+2*c[4]*c[9]*c[16]*c[17], c[5]*c[13]^2*c[14]-z^2*c[9]^2*c[14]^2-c[5]*c[13]^2*c[16]-2*z^2*c[9]^2*c[14]*c[16]+2*c[4]*c[13]*c[14]*c[16]-z*c[7]^2*c[15]*c[16]+z^2*c[7]*c[9]*c[15]*c[16]+z*c[4]*c[13]*c[15]*c[16]+c[7]^2*c[16]^2-z*c[7]*c[9]*c[16]^2-z^2*c[9]^2*c[16]^2-c[4]*c[13]*c[16]^2-c[7]^2*c[10]*c[17]+z*c[7]^2*c[11]*c[17]-z^3*c[9]^2*c[11]*c[17]+2*z^2*c[7]^2*c[12]*c[17]+2*z^3*c[7]*c[9]*c[12]*c[17]-c[9]^2*c[12]*c[17]-2*c[5]*c[7]*c[13]*c[17]-2*z*c[5]*c[9]*c[13]*c[17]-2*z*c[4]*c[11]*c[13]*c[17]-2*z^2*c[4]*c[12]*c[13]*c[17]+2*c[4]*c[7]*c[14]*c[17]+2*z*c[4]*c[9]*c[14]*c[17]-2*z^2*c[4]*c[9]*c[15]*c[17]-4*c[4]*c[7]*c[16]*c[17]-6*z*c[4]*c[9]*c[16]*c[17], c[5]*c[12]*c[13]^2-z^3*c[5]*c[7]*c[13]*c[15]+2*z^2*c[5]*c[7]*c[13]*c[16]-z^3*c[5]*c[9]*c[13]*c[16]+3*c[4]*c[12]*c[13]*c[16]+2*z^3*c[4]*c[9]*c[14]*c[16]-z^3*c[4]*c[7]*c[15]*c[16]+2*z^2*c[4]*c[7]*c[16]^2+z^3*c[4]*c[9]*c[16]^2-2*z^2*c[5]*c[7]^2*c[17]+2*z^3*c[5]*c[7]*c[9]*c[17]-2*z^2*c[4]*c[7]*c[10]*c[17]-4*z^3*c[4]*c[7]*c[11]*c[17]+2*c[4]*c[7]*c[12]*c[17]+4*z*c[4]*c[9]*c[12]*c[17]+z^2*c[4]*c[5]*c[13]*c[17]+4*z^3*c[4]^2*c[15]*c[17]+3*z^2*c[4]^2*c[16]*c[17], c[5]*c[9]*c[12]*c[13]-(1/4)*z*c[5]^2*c[13]^2+(1/4)*z^3*c[5]*c[9]^2*c[14]-(1/4)*z^2*c[5]*c[7]^2*c[15]-(1/4)*z^3*c[5]*c[7]*c[9]*c[15]-(3/4)*c[5]*c[9]^2*c[15]+(3/4)*z^2*c[4]*c[5]*c[13]*c[15]+(3/4)*z^3*c[4]^2*c[15]^2+(1/4)*z^2*c[5]*c[7]*c[9]*c[16]-(1/4)*z^3*c[5]*c[9]^2*c[16]-(1/2)*z^3*c[4]*c[9]*c[11]*c[16]+(1/2)*z^3*c[4]*c[7]*c[12]*c[16]+(1/4)*z*c[4]*c[5]*c[13]*c[16]-(1/4)*z^2*c[4]^2*c[15]*c[16]-(1/4)*z*c[4]^2*c[16]^2-(1/2)*z*c[4]*c[5]*c[7]*c[17]-(3/2)*z^2*c[4]*c[5]*c[9]*c[17]+(1/4)*z*c[4]^2*c[10]*c[17]-(5/4)*z^3*c[4]^2*c[12]*c[17], c[9]^2*c[11]*c[13]+z*c[9]^2*c[12]*c[13]+(1/2)*z*c[5]*c[7]*c[13]^2+(1/2)*z^2*c[5]*c[9]*c[13]^2+z^2*c[4]*c[11]*c[13]^2+z^3*c[4]*c[12]*c[13]^2-(1/2)*c[9]^3*c[14]-(1/2)*z^2*c[4]*c[9]*c[13]*c[14]+(1/2)*z^2*c[7]^3*c[15]-z^3*c[7]^2*c[9]*c[15]-c[7]*c[9]^2*c[15]-(3/2)*z^2*c[4]*c[7]*c[13]*c[15]+z^3*c[4]*c[9]*c[13]*c[15]-(1/2)*z^2*c[7]^2*c[9]*c[16]+(3/2)*z^3*c[7]*c[9]^2*c[16]+c[9]^3*c[16]-z*c[4]*c[7]*c[13]*c[16]+2*z^2*c[4]*c[9]*c[13]*c[16]+(1/2)*z*c[4]*c[7]^2*c[17]-(1/2)*z^3*c[4]*c[9]^2*c[17], c[7]^2*c[12]*c[16]^2-z*c[7]*c[9]*c[12]*c[16]^2+z^2*c[9]^2*c[12]*c[16]^2+z^2*c[5]*c[7]*c[13]*c[16]^2+z^3*c[4]*c[9]*c[14]*c[16]^2-z^3*c[4]*c[7]*c[15]*c[16]^2-c[4]*c[9]*c[15]*c[16]^2+2*z^2*c[4]*c[7]*c[16]^3-c[7]^2*c[10]*c[12]*c[17]-2*z^2*c[7]^2*c[12]^2*c[17]+c[9]^2*c[12]^2*c[17]-(1/4)*z^2*c[5]^2*c[13]^2*c[17]-(1/4)*c[5]*c[9]^2*c[14]*c[17]+(7/4)*z^3*c[5]*c[7]^2*c[15]*c[17]+(5/4)*c[5]*c[7]*c[9]*c[15]*c[17]-(3/4)*z*c[5]*c[9]^2*c[15]*c[17]+2*z^2*c[4]*c[9]*c[12]*c[15]*c[17]-(5/4)*z^3*c[4]*c[5]*c[13]*c[15]*c[17]-(7/4)*c[4]^2*c[15]^2*c[17]-z^2*c[5]*c[7]^2*c[16]*c[17]-(7/4)*z^3*c[5]*c[7]*c[9]*c[16]*c[17]-(3/4)*c[5]*c[9]^2*c[16]*c[17]-2*z^2*c[4]*c[7]*c[10]*c[16]*c[17]-2*z^3*c[4]*c[7]*c[11]*c[16]*c[17]+(1/2)*c[4]*c[9]*c[11]*c[16]*c[17]+(7/2)*c[4]*c[7]*c[12]*c[16]*c[17]+2*z*c[4]*c[9]*c[12]*c[16]*c[17]-(7/4)*z^2*c[4]*c[5]*c[13]*c[16]*c[17]+(7/4)*z^3*c[4]^2*c[15]*c[16]*c[17]+(3/4)*z^2*c[4]^2*c[16]^2*c[17]+(3/2)*z^2*c[4]*c[5]*c[7]*c[17]^2-(1/2)*z^3*c[4]*c[5]*c[9]*c[17]^2+(1/4)*z^2*c[4]^2*c[10]*c[17]^2+(5/4)*c[4]^2*c[12]*c[17]^2, c[5]*c[7]*c[13]^2*c[16]+z*c[5]*c[9]*c[13]^2*c[16]-z^3*c[9]^3*c[14]*c[16]+z*c[4]*c[9]*c[13]*c[14]*c[16]+z*c[7]^3*c[15]*c[16]-2*z^2*c[7]^2*c[9]*c[15]*c[16]+2*z^3*c[7]*c[9]^2*c[15]*c[16]-3*z*c[4]*c[7]*c[13]*c[15]*c[16]+2*z^2*c[4]*c[9]*c[13]*c[15]*c[16]-z*c[7]^2*c[9]*c[16]^2+z^2*c[7]*c[9]^2*c[16]^2-2*z^3*c[9]^3*c[16]^2+4*z*c[4]*c[9]*c[13]*c[16]^2-2*c[9]^3*c[11]*c[17]+2*z^2*c[7]^3*c[12]*c[17]+2*z^3*c[7]^2*c[9]*c[12]*c[17]-2*z*c[9]^3*c[12]*c[17]-2*c[5]*c[7]^2*c[13]*c[17]-4*z*c[5]*c[7]*c[9]*c[13]*c[17]-2*z^2*c[5]*c[9]^2*c[13]*c[17]-2*z^2*c[4]*c[9]*c[11]*c[13]*c[17]-2*z^3*c[4]*c[9]*c[12]*c[13]*c[17]-2*z^2*c[4]*c[9]^2*c[14]*c[17]+2*c[4]^2*c[13]*c[14]*c[17]+2*z*c[4]*c[7]^2*c[15]*c[17]-2*z^2*c[4]*c[7]*c[9]*c[15]*c[17]-4*z*c[4]^2*c[13]*c[15]*c[17]-c[4]*c[7]^2*c[16]*c[17]-6*z*c[4]*c[7]*c[9]*c[16]*c[17]+z^2*c[4]*c[9]^2*c[16]*c[17]-6*c[4]^2*c[13]*c[16]*c[17]+2*c[4]^2*c[7]*c[17]^2+2*z*c[4]^2*c[9]*c[17]^2, c[5]^2*c[13]^2*c[16]-z^2*c[5]*c[9]^2*c[14]*c[16]+z*c[5]*c[7]^2*c[15]*c[16]-3*c[5]*c[7]^2*c[16]^2+4*z*c[5]*c[7]*c[9]*c[16]^2-3*z^2*c[5]*c[9]^2*c[16]^2+6*c[4]*c[5]*c[13]*c[16]^2+3*c[4]^2*c[14]*c[16]^2-3*z*c[4]^2*c[15]*c[16]^2+3*c[4]^2*c[16]^3+3*c[5]*c[7]^2*c[10]*c[17]-2*z*c[5]*c[7]^2*c[11]*c[17]+4*z^3*c[5]*c[9]^2*c[11]*c[17]+6*z^2*c[5]*c[7]^2*c[12]*c[17]-6*z^3*c[5]*c[7]*c[9]*c[12]*c[17]-3*c[5]*c[9]^2*c[12]*c[17]-8*c[5]^2*c[7]*c[13]*c[17]-4*z*c[5]^2*c[9]*c[13]*c[17]-4*z^2*c[4]*c[5]*c[12]*c[13]*c[17]-8*z*c[4]*c[5]*c[9]*c[14]*c[17]+5*z*c[4]^2*c[11]*c[14]*c[17]+6*z*c[4]*c[5]*c[7]*c[15]*c[17]-2*z^2*c[4]*c[5]*c[9]*c[15]*c[17]-8*z*c[4]^2*c[10]*c[15]*c[17]-3*z^3*c[4]^2*c[12]*c[15]*c[17]-2*c[4]*c[5]*c[7]*c[16]*c[17]+2*z*c[4]*c[5]*c[9]*c[16]*c[17]-6*c[4]^2*c[10]*c[16]*c[17]+3*z*c[4]^2*c[11]*c[16]*c[17]-9*z^2*c[4]^2*c[12]*c[16]*c[17]+4*c[4]^2*c[5]*c[17]^2, c[5]^2*c[13]^3-z^2*c[5]*c[9]^2*c[13]*c[14]+z*c[5]*c[7]^2*c[13]*c[15]-3*c[5]*c[7]^2*c[13]*c[16]+4*z*c[5]*c[7]*c[9]*c[13]*c[16]-3*z^2*c[5]*c[9]^2*c[13]*c[16]+6*c[4]*c[5]*c[13]^2*c[16]+3*c[4]^2*c[13]*c[14]*c[16]-3*z*c[4]^2*c[13]*c[15]*c[16]+3*c[4]^2*c[13]*c[16]^2+3*c[5]*c[7]^3*c[17]-5*z*c[5]*c[7]^2*c[9]*c[17]+5*z^2*c[5]*c[7]*c[9]^2*c[17]-3*z^3*c[5]*c[9]^3*c[17]+2*z^3*c[4]*c[9]^2*c[11]*c[17]-2*z^3*c[4]*c[7]*c[9]*c[12]*c[17]-7*c[4]*c[5]*c[7]*c[13]*c[17]+5*z*c[4]*c[5]*c[9]*c[13]*c[17]-2*z*c[4]^2*c[11]*c[13]*c[17]-2*z^2*c[4]^2*c[12]*c[13]*c[17]-3*c[4]^2*c[7]*c[14]*c[17]-z*c[4]^2*c[9]*c[14]*c[17]+z*c[4]^2*c[7]*c[15]*c[17]-z^2*c[4]^2*c[9]*c[15]*c[17]-3*c[4]^2*c[7]*c[16]*c[17]+5*z*c[4]^2*c[9]*c[16]*c[17]+4*c[4]^3*c[17]^2, c[5]*c[7]^2*c[13]^2+2*z*c[5]*c[7]*c[9]*c[13]^2+z^2*c[5]*c[9]^2*c[13]^2+z^3*c[7]*c[9]^3*c[14]+c[9]^4*c[14]-z*c[4]*c[7]*c[9]*c[13]*c[14]+3*z^2*c[4]*c[9]^2*c[13]*c[14]-2*c[4]^2*c[13]^2*c[14]+z*c[7]^4*c[15]-z^2*c[7]^3*c[9]*c[15]-3*z*c[4]*c[7]^2*c[13]*c[15]+z^2*c[4]*c[7]*c[9]*c[13]*c[15]+2*z*c[4]^2*c[13]^2*c[15]-z*c[7]^3*c[9]*c[16]+2*z^2*c[7]^2*c[9]^2*c[16]-z^3*c[7]*c[9]^3*c[16]-2*c[4]*c[7]^2*c[13]*c[16]+4*z*c[4]*c[7]*c[9]*c[13]*c[16]-2*z^2*c[4]*c[9]^2*c[13]*c[16]+4*c[4]^2*c[13]^2*c[16]+c[4]*c[7]^3*c[17]+z*c[4]*c[7]^2*c[9]*c[17]-z^2*c[4]*c[7]*c[9]^2*c[17]-z^3*c[4]*c[9]^3*c[17], c[5]^2*c[7]*c[13]^2+z*c[5]^2*c[9]*c[13]^2-z^3*c[5]*c[9]^3*c[14]+z*c[4]*c[5]*c[9]*c[13]*c[14]+z*c[5]*c[7]^3*c[15]-2*z^2*c[5]*c[7]^2*c[9]*c[15]+2*z^3*c[5]*c[7]*c[9]^2*c[15]+2*c[5]*c[9]^3*c[15]-3*z*c[4]*c[5]*c[7]*c[13]*c[15]+2*z^2*c[4]^2*c[7]*c[15]^2-2*z^3*c[4]^2*c[9]*c[15]^2-z*c[5]*c[7]^2*c[9]*c[16]+3*z^2*c[5]*c[7]*c[9]^2*c[16]-2*z^3*c[5]*c[9]^3*c[16]+2*z^3*c[4]*c[9]^2*c[11]*c[16]-2*z^3*c[4]*c[7]*c[9]*c[12]*c[16]+2*c[4]*c[5]*c[7]*c[13]*c[16]+4*z*c[4]*c[5]*c[9]*c[13]*c[16]+2*z*c[4]^2*c[9]*c[14]*c[16]-2*z*c[4]^2*c[7]*c[15]*c[16]-2*z^2*c[4]^2*c[9]*c[15]*c[16]+2*c[4]^2*c[7]*c[16]^2+4*z*c[4]^2*c[9]*c[16]^2-3*c[4]*c[5]*c[7]^2*c[17]+2*z*c[4]*c[5]*c[7]*c[9]*c[17]+5*z^2*c[4]*c[5]*c[9]^2*c[17]-2*c[4]^2*c[7]*c[10]*c[17]-6*z*c[4]^2*c[7]*c[11]*c[17]-6*z^2*c[4]^2*c[7]*c[12]*c[17]-2*z^3*c[4]^2*c[9]*c[12]*c[17]+6*z*c[4]^3*c[15]*c[17]+6*c[4]^3*c[16]*c[17] ];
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


// ---------- final1122 item 3: explicit exact point (instead of methods a-d)
GBQ := Gens;  // final1122: the reduced GB over K does not finish; Gens generate Q, enough for the onQ check
PTT<tt> := PolynomialRing(F);
fL := tt^2 + (12*z^2 - 63*z)*tt + 1/4*(-216*z^3 + 81*z^2 + 2916*z - 144);
L := Degree(fL) eq 1 select F else ext< F | fL >;
Ft := L;
pt := [ L!s : s in [ [ 0, 0 ], [ 0, 0 ], [ 0, 0 ], [ -6, 0 ], [ 1/4507734433*(7906447332*z^3 + 6648190992*z^2 - 16303532904*z - 16753427964), 1/4507734433*(-418726152*z^3 + 207738432*z^2 + 46426720*z + 412377552) ], [ 0, 0 ], [ 6*z, 0 ], [ -9, 0 ], [ -6, 0 ], [ 6, 0 ], [ 6*z^3, 0 ], [ -6*z^2, 0 ], [ 1/2*(-12*z^2 - 27*z), 0 ], [ -9, 0 ], [ -9*z^3, 0 ], [ -9, 0 ], [ 0, 1 ] ] ];
sImg := [ Ft | ]; zImg := Ft!z; params := []; need := 0; method := "POINT";
assert forall{ g : g in Gens | Evaluate(g, pt) eq 0 };
JacP := Matrix(L, #Gens, NC, [ [ Evaluate(Derivative(g, c[k]), pt) : k in [1..NC] ] : g in Gens ]);
TVP := KernelMatrix(Transpose(JacP));
printf "POINT %o field_degree_over_K=%o tangent_dim=%o dimQ=%o smooth=%o\n", Sprintf("%o %o %o", StratumId, Combo, CompId), Degree(fL), Nrows(TVP), dimQ, Nrows(TVP) eq dimQ;
assert Nrows(TVP) eq dimQ;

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
end if;

// ---------- relation matrix, rank, Hilbert series
etaF := [ zImg^E[i] * &*[ Ft | sImg[j]^P[j][i] : j in [1..m] ] : i in [1..D] ];
Mg := ZeroMatrix(Ft, NR, D^2);
for t in Entries do Mg[t[1], t[2]] +:= pt[t[3]] * &*[ etaF[i]^t[4][i] : i in [1..D] ]; end for;
rk := Rank(Mg);
if rk ne NRel then
    printf "VERDICT %o %o method=%o rank=%o (%.1os)\n", label, rk lt NRel select "DEAD_LOW_RANK" else "IMPOSSIBLE_RANK", method, rk, Realtime(t0);
end if;
// two-generator lemma on the relation SPACE (exact, generic point): a regular algebra has at most one relation in
// k<x_i, x_j>, i.e. dim R cap U(x)U = NRel - rank(Mg on the columns outside U(x)U) <= 1 for every pair.  (Stage B's
// M2TWO / two0 minors only cover rows structurally confined to the pair; see tg_filter.m.)
for pr in [ <a, b> : a in [1..D], b in [1..D] | a lt b ] do
    Wtg := [ (x-1)*D + y : x in [pr[1], pr[2]], y in [pr[1], pr[2]] ];
    dtg := NRel - Rank(Submatrix(Mg, [1..NR], [ j : j in [1..D^2] | not j in Wtg ]));
    if dtg ge 2 then
        printf "VERDICT %o DEAD_TWO_GENERATOR method=%o pair=%o confined_relations=%o (%.1os)\n", label, method, [pr[1], pr[2]], dtg, Realtime(t0);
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


// tangent directions of V(Q) at the point, pushed into the relation matrix (Mg is linear in c)
TangentMgs := [];
for r in [1..Nrows(TVP)] do
    MgV := ZeroMatrix(Ft, NR, D^2);
    for t in Entries do MgV[t[1], t[2]] +:= TVP[r, t[3]] * &*[ etaF[i]^t[4][i] : i in [1..D] ]; end for;
    Append(~TangentMgs, MgV);
end for;

OBEXP_HH2 := -1; OBEXP_KS := -1;
NESEED := 1;
// ---- stage K tail (appended to a stage-C candidate job with DoHilbert := false):
// Koszul certificate at the generic point.  A = T(V)/(R), A^! = T(V*)/(R^perp),
// R^perp = right kernel of the generic relation matrix (pairing x_a^* x_b^* . x_c x_d
// = delta_ac delta_bd).
// NECESSARY conditions (a regular A with D generators and C(D,2) quadratic
// relations has minimal resolution A <- A(-1)^D <- A(-2)^.. <- .. <- A(-D) by
// Gorenstein symmetry, so it is Koszul and A^! = E(A) is Frobenius):
//   a. H_{A^!} = (1+t)^D           -- else DEAD_DUAL_HILBERT;
//   b. A^! Frobenius: the pairings A^!_i x A^!_{D-i} -> A^!_D nondegenerate
//                                   -- else DEAD_DUAL_FROBENIUS.
//   Both from GroebnerBasis(rels!, D+1): exact dims in degree <= D+1 and exact
//   normal forms in degree D.
// SUFFICIENT: for one of the D! variable orders, on A^! or its opposite
// (reversed words), GroebnerBasis(rels!, 3) has only degree-2 elements (the
// degree-3 overlaps resolve => a GB by the diamond lemma) => A^! PBW => A^!
// and A Koszul; with a, b and Smith (Koszul A is AS-Gorenstein iff A^! is
// Frobenius) => CERTIFIED_REGULAR.  Otherwise NOT_PBW (still a candidate).
function StdWords(LMs, n)
    res := [];
    for w in CartesianPower([1..D], n) do
        ws := [w[i] : i in [1..n]]; std := true;
        for lm in LMs do
            l := #lm; if l gt n then continue; end if;
            for st in [1..(n-l+1)] do if ws[st..st+l-1] eq lm then std := false; break; end if; end for;
            if not std then break; end if;
        end for;
        if std then Append(~res, ws); end if;
    end for;
    return res;
end function;

tK := Realtime();
Kmat := KernelMatrix(Transpose(Mg));              // rows v with Mg v^T = 0, i.e. R^perp
nDual := Nrows(Kmat);
printf "KOSZUL %o dual_relations=%o\n", label, nDual;
FAd := FreeAlgebra(Ft, D);
ys := [ FAd.i : i in [1..D] ];
expH := [ Binomial(D, i) : i in [0..D] ] cat [0];
dualRels := func< pm, op | [ &+[ FAd | Kmat[r, j] * (op select ys[pm[(j-1) mod D + 1]] * ys[pm[(j-1) div D + 1]]
                                        else ys[pm[(j-1) div D + 1]] * ys[pm[(j-1) mod D + 1]])
                   : j in [1..D^2] | Kmat[r, j] ne 0 ] : r in [1..nDual] ] >;
// ---- necessary conditions
GB0 := GroebnerBasis(dualRels([1..D], false), D+1);
LM0 := [ ElementToSequence(LeadingMonomial(g)) : g in GB0 ];
B := [ StdWords(LM0, n) : n in [0..D+1] ];
H := [ #B[n+1] : n in [0..D+1] ];
printf "KOSZUL %o dual hilbert %o (%.1os)\n", label, H, Realtime(tK);
kverdict := "";
if H ne expH then
    kverdict := "DEAD_DUAL_HILBERT"; kwhy := Sprintf("hilbert=%o", H);
else
    top := B[D+1][1];
    word := func< w | &*[ FAd | ys[a] : a in w ] >;
    // coefficient of the word top in f (f in normal form)
    coefTop := func< f | &+[ Ft | Coefficients(f)[k] : k in [1..#Monomials(f)]
                             | ElementToSequence(Monomials(f)[k]) eq top ] >;
    for i in [1..D-1] do
        Pm := Matrix(Ft, #B[i+1], #B[D-i+1],
              [ [ coefTop(NormalForm(word(u) * word(v), GB0)) : v in B[D-i+1] ] : u in B[i+1] ]);
        if Rank(Pm) ne #B[i+1] then
            kverdict := "DEAD_DUAL_FROBENIUS"; kwhy := Sprintf("pairing_%o_%o_degenerate", i, D-i); break;
        end if;
    end for;
end if;
// ---- sufficient: a quadratic GB in some order
tried := 0;
if kverdict eq "" then
    kverdict := "NOT_PBW";
    for op in [false, true] do
    for pi in Sym(D) do
        tried +:= 1;
        pm := [ i^pi : i in [1..D] ];
        GBd := GroebnerBasis(dualRels(pm, op), 3);
        if forall{g : g in GBd | Degree(g) eq 2} then
            kverdict := "CERTIFIED_REGULAR"; kwhy := Sprintf("order=%o op=%o", pm, op);
            break op;
        end if;
    end for;
    end for;
end if;
if kverdict eq "NOT_PBW" then kwhy := Sprintf("no quadratic GB in %o orders", tried); end if;
printf "KVERDICT %o %o %o (%.1os, total %.1os)\n", label, kverdict, kwhy, Realtime(tK), Realtime(t0);

// ---- stage R tail: finite regularity certificates (fromClaude/finite_regularity_certificates.md).
// Appended after the stage-K tail (its final quit; removed), so Mg, Ft, label,
// kverdict (and the generic A^! Hilbert (1+t)^D / Frobenius checks) are available.
// Only a missing Koszul certificate separates a NOT_PBW candidate from CERTIFIED_REGULAR
// (Smith: Koszul + A^! Frobenius => AS-regular).
//
// Test D (degeneration + semicontinuity).  The torus (G_m)^D acts on V(x)V with weight
// lam_a + lam_b on x_a x_b and preserves the family, so lim_{t->0} lam(t).R = in_lam(R)
// (span of the lowest-weight parts) lies in the closure of the image of the component in
// Gr(NRel, V(x)V), an irreducible family of NRel-dim relation spaces containing the generic
// R.  (This subsumes the note's face restrictions of the coefficient vector: when the face
// point has rank NRel its relation space IS in_lam(R); in_lam(R) always has rank NRel.)
// Lemma: if p = in_lam(R) has H_{A_p^!} = (1+t)^D and A_p is Koszul (A_p^! has a quadratic
// GB in some order), then, as H_{A^!} = (1+t)^D generically too, the Koszul complex is
// exact at the generic point (semicontinuity, induction on the internal degree).
// lam runs over [-LamMax..LamMax]^(D-1) x {0} (lam and lam + const give the same space);
// distinct initial spaces are tested, not a proof that no degeneration works.
//
// Test O (Ore extension), at the generic point, for each i and for A and A^op:
//   1. no x_i x_i term;  2.-3. the projections of R onto x_i(x)V' and V'(x)x_i have rank
//   D-1 and the same kernel R' = R cap V'(x)V' (dim NRel-(D-1)), so the other relations
//   are x_i v_a - sigma(v_a) x_i - delta(v_a) with sigma invertible;
//   4. (sigma(x)sigma)(R') = R';  5. (delta(x)1 + sigma(x)delta)(R') in R'V' + V'R';
//   6. B' = T(V')/(R') regular of dim D-1, certified recursively by CertReg: in dim 2,
//      Zhang (k<x,y>/(x^T M x) is AS-regular iff M is invertible); otherwise
//      H_{B'^!} = (1+t)^(D-1), B'^! Frobenius and B' Koszul by a quadratic GB of B'^! or of
//      a degeneration of B' (Test D for the torus orbit closure of B'), or again by an Ore
//      structure; in dim 3 the ATV criterion (standard + nondegenerate point scheme)
//      decides.  Then A = B'[x_i; sigma, delta] is AS-regular.
//   NB: if B' has a quadratic GB then so has A (x_i largest), so for NOT_PBW candidates
//   the certificate has to come from a degeneration or from the dim-2 Zhang criterion
//   (e.g. k<x1,x4>/(x1^2 + c x4^2) in st003: no torus degeneration, as sqrt(-c) is needed).
// Neither test proves non-regularity.
if not assigned LamMax then LamMax := 3; end if;
if not assigned RunOnCertified then RunOnCertified := false; end if;
tR := Realtime();

function StdW(LMs, n, d)          // words of length d in n letters avoiding the LMs
    res := [];
    for w in CartesianPower([1..n], d) do
        ws := [w[i] : i in [1..d]]; std := true;
        for lm in LMs do
            l := #lm; if l gt d then continue; end if;
            for st in [1..(d-l+1)] do if ws[st..st+l-1] eq lm then std := false; break; end if; end for;
            if not std then break; end if;
        end for;
        if std then Append(~res, ws); end if;
    end for;
    return res;
end function;

// relations of A^! in the free algebra FAd, variables renamed by pm, words reversed if op
function DualRelsR(FAd, Kmat, n, pm, op)
    ys := [ FAd.i : i in [1..n] ];
    return [ &+[ FAd | Kmat[r, j] * (op select ys[pm[(j-1) mod n + 1]] * ys[pm[(j-1) div n + 1]]
                                     else ys[pm[(j-1) div n + 1]] * ys[pm[(j-1) mod n + 1]])
                 : j in [1..n^2] | Kmat[r, j] ne 0 ] : r in [1..Nrows(Kmat)] ];
end function;

// A^! for R = rowspace(Rm) (n^2 columns): Hilbert series up to degree n+1, Frobenius
function DualHF(Rm, n)
    Kmat := KernelMatrix(Transpose(Rm));
    FAd := FreeAlgebra(BaseRing(Rm), n);
    GB := GroebnerBasis(DualRelsR(FAd, Kmat, n, [1..n], false), n+1);
    LM := [ ElementToSequence(LeadingMonomial(g)) : g in GB ];
    Bw := [ StdW(LM, n, d) : d in [0..n+1] ];
    H := [ #b : b in Bw ];
    if H ne [ Binomial(n, i) : i in [0..n] ] cat [0] then return H, false; end if;
    top := Bw[n+1][1];
    word := func< w | &*[ FAd | FAd.a : a in w ] >;
    coefTop := func< f | &+[ BaseRing(Rm) | Coefficients(f)[k] : k in [1..#Monomials(f)]
                             | ElementToSequence(Monomials(f)[k]) eq top ] >;
    for i in [1..n-1] do
        Pm := Matrix(BaseRing(Rm), #Bw[i+1], #Bw[n-i+1],
              [ [ coefTop(NormalForm(word(u) * word(v), GB)) : v in Bw[n-i+1] ] : u in Bw[i+1] ]);
        if Rank(Pm) ne #Bw[i+1] then return H, false; end if;
    end for;
    return H, true;
end function;

// quadratic GB of A^! in one of the n! orders (or on the opposite); H from its leading words
function PBWSearch(Rm, n)
    Kmat := KernelMatrix(Transpose(Rm));
    FAd := FreeAlgebra(BaseRing(Rm), n);
    for op in [false, true] do
        for pi in Sym(n) do
            pm := [ i^pi : i in [1..n] ];
            GB := GroebnerBasis(DualRelsR(FAd, Kmat, n, pm, op), 3);
            if forall{g : g in GB | Degree(g) eq 2} then
                LM := [ ElementToSequence(LeadingMonomial(g)) : g in GB ];
                return true, Sprintf("order=%o op=%o", pm, op), [ #StdW(LM, n, d) : d in [0..n+1] ];
            end if;
        end for;
    end for;
    return false, "", [];
end function;

// in_lam(R): echelon with columns sorted by weight, keep each row's lowest-weight part
function InitialSpace(Rm, n, lam)
    wt := [ lam[(j-1) div n + 1] + lam[(j-1) mod n + 1] : j in [1..n^2] ];
    perm := [1..n^2];
    Sort(~perm, func< x, y | wt[x] ne wt[y] select wt[x] - wt[y] else x - y >);
    E := EchelonForm(Matrix(BaseRing(Rm), Nrows(Rm), n^2, [ [ Rm[r, perm[j]] : j in [1..n^2] ] : r in [1..Nrows(Rm)] ]));
    rows := [];
    for r in [1..Nrows(E)] do
        pv := [ j : j in [1..n^2] | E[r, j] ne 0 ];
        if #pv eq 0 then continue; end if;
        w0 := wt[perm[pv[1]]];
        row := [ BaseRing(Rm)!0 : j in [1..n^2] ];
        for j in pv do if wt[perm[j]] eq w0 then row[perm[j]] := E[r, j]; end if; end for;
        Append(~rows, row);
    end for;
    return EchelonForm(Matrix(BaseRing(Rm), #rows, n^2, rows));
end function;

// Test D: search the initial spaces for a Koszul point with H_{A_p^!} = (1+t)^n
function DegenSearch(Rm, n, L)
    expH := [ Binomial(n, i) : i in [0..n] ] cat [0];
    R0 := EchelonForm(Rm);
    seen := [ R0 ];
    npbw := 0; nbadH := 0;
    for v in CartesianPower([-L..L], n-1) do
        lam := [ v[i] : i in [1..n-1] ] cat [0];
        In := InitialSpace(Rm, n, lam);
        if exists{S : S in seen | S eq In} then continue; end if;
        Append(~seen, In);
        ok, why, H := PBWSearch(In, n);
        if not ok then continue; end if;
        npbw +:= 1;
        if H ne expH then nbadH +:= 1; continue; end if;
        return true, Sprintf("lam=%o %o initial_spaces_tried=%o", lam, why, #seen - 1);
    end for;
    return false, Sprintf("initial_spaces=%o pbw=%o pbw_wrong_dual_hilbert=%o", #seen - 1, npbw, nbadH);
end function;

forward CertReg;

// Test O for x_i, R = rowspace(Rb) (independent rows), n variables
function OreTest(Rb, n, i, L)
    Fb := BaseRing(Rb); nr := Nrows(Rb);
    col := func< a, b | (a-1)*n + b >;
    if exists{r : r in [1..nr] | Rb[r, col(i, i)] ne 0} then return false, "xi^2_term"; end if;
    Vp := [ a : a in [1..n] | a ne i ]; k := n - 1;
    P1 := Matrix(Fb, nr, k, [ [ Rb[r, col(i, b)] : b in Vp ] : r in [1..nr] ]);
    P2 := Matrix(Fb, nr, k, [ [ Rb[r, col(a, i)] : a in Vp ] : r in [1..nr] ]);
    if Rank(P1) ne k or Rank(P2) ne k or Rank(HorizontalJoin(P1, P2)) ne k then
        return false, Sprintf("projections_rank_%o_%o_%o", Rank(P1), Rank(P2), Rank(HorizontalJoin(P1, P2)));
    end if;
    Rp := KernelMatrix(P1) * Rb;                      // R' (supported on V'(x)V')
    lc := func< p, q | (p-1)*k + q >;                  // local index on V'(x)V'
    Rp3 := Matrix(Fb, Nrows(Rp), k^2, [ [ Rp[r, col(Vp[(j-1) div k + 1], Vp[(j-1) mod k + 1])] : j in [1..k^2] ] : r in [1..Nrows(Rp)] ]);
    G := Solution(P1, IdentityMatrix(Fb, k));          // G * P1 = I
    Ra := G * Rb;                                     // x_i v_a - sigma(v_a) x_i - delta(v_a)
    S := Matrix(Fb, k, k, [ [ -Ra[a, col(Vp[a2], i)] : a2 in [1..k] ] : a in [1..k] ]);
    dl := [ [ -Ra[a, col(Vp[(j-1) div k + 1], Vp[(j-1) mod k + 1])] : j in [1..k^2] ] : a in [1..k] ];
    inRow := func< M, v | Rank(VerticalJoin(M, Matrix(Fb, 1, Ncols(M), v))) eq Rank(M) >;
    // 4. (sigma (x) sigma)(R') = R'
    for r in [1..Nrows(Rp3)] do
        Mr := Matrix(Fb, k, k, [ Rp3[r, j] : j in [1..k^2] ]);
        T := Transpose(S) * Mr * S;
        if not inRow(Rp3, [ T[(j-1) div k + 1, (j-1) mod k + 1] : j in [1..k^2] ]) then
            return false, "sigma_not_automorphism";
        end if;
    end for;
    // 5. (delta (x) 1 + sigma (x) delta)(R') in I_3(B')
    c3 := func< a, b, c | ((a-1)*k + (b-1))*k + c >;
    I3 := [];
    for r in [1..Nrows(Rp3)] do
        for c in [1..k] do
            v := [ Fb!0 : j in [1..k^3] ];
            for a, b in [1..k] do v[c3(a, b, c)] +:= Rp3[r, lc(a, b)]; end for;
            Append(~I3, v);
            v := [ Fb!0 : j in [1..k^3] ];
            for a, b in [1..k] do v[c3(c, a, b)] +:= Rp3[r, lc(a, b)]; end for;
            Append(~I3, v);
        end for;
    end for;
    I3m := Matrix(Fb, #I3, k^3, I3);
    for r in [1..Nrows(Rp3)] do
        v := [ Fb!0 : j in [1..k^3] ];
        for p, q in [1..k] do
            cf := Rp3[r, lc(p, q)];
            if cf eq 0 then continue; end if;
            for a, b in [1..k] do
                v[c3(a, b, q)] +:= cf * dl[p][lc(a, b)];                 // delta(v_p) v_q
                for p2 in [1..k] do
                    v[c3(p2, a, b)] +:= cf * S[p, p2] * dl[q][lc(a, b)]; // sigma(v_p) delta(v_q)
                end for;
            end for;
        end for;
        if not inRow(I3m, v) then return false, "delta_not_sigma_derivation"; end if;
    end for;
    isDelta0 := forall{a : a in [1..k] | forall{x : x in dl[a] | x eq 0}};
    // 6. B' regular of dim k (recursively)
    ok, why := CertReg(Rp3, k, L);
    return ok, Sprintf("%o[delta0=%o B'(%o):%o]", ok select "ore" else "ore_ok_B'_not_certified", isDelta0, k, why);
end function;

// ATV: 3 generators, 3 relations, B^! Frobenius with H = (1+t)^3 (standard, i.e. a
// twisted superpotential): regular iff nondegenerate, i.e. the multilinearised forms
// sum c_ik a_i b_k = M1(a) b = M2(b) a have rank M1 >= 2 and rank M2 >= 2 on all of P^2
// (the point scheme is the graph of an automorphism) -- as in dim3/pointscheme_tail.m.
function ATVNondegenerate(Rm)
    P3 := PolynomialRing(BaseRing(Rm), 3, "grevlex");
    M1 := Matrix(P3, Nrows(Rm), 3, [ [ &+[ P3 | Rm[r, (i-1)*3 + k] * P3.i : i in [1..3] ] : k in [1..3] ] : r in [1..Nrows(Rm)] ]);
    M2 := Matrix(P3, Nrows(Rm), 3, [ [ &+[ P3 | Rm[r, (i-1)*3 + k] * P3.k : k in [1..3] ] : i in [1..3] ] : r in [1..Nrows(Rm)] ]);
    d1 := Dimension(ideal< P3 | Minors(M1, 2) >); d2 := Dimension(ideal< P3 | Minors(M2, 2) >);
    return d1 le 0 and d2 le 0, Sprintf("rank<=1_loci_affine_dims=%o,%o", d1, d2);
end function;

// regularity certificate for T(V)/(R), dim V = n, R = rowspace(Rm) (independent rows):
//   n = 2, one relation sum m_ab x_a x_b with M invertible (Zhang: AS-regular of dim 2);
//   n = 3, 3 relations: A^! Frobenius (standard) and ATV nondegenerate (exact criterion);
//   else H_{A^!} = (1+t)^n and A^! Frobenius, and Koszul by a quadratic GB of A^! or of
//   a torus degeneration (Test D), or an Ore extension of a certified B' (Test O).
function CertReg(Rm, n, L)
    if n eq 2 then
        if Nrows(Rm) eq 1 and Rm[1,1]*Rm[1,4] - Rm[1,2]*Rm[1,3] ne 0 then return true, "zhang"; end if;
        return false, "dim2_singular";
    end if;
    H, frob := DualHF(Rm, n);
    if not frob then return false, Sprintf("dual_hilbert=%o_frobenius=%o", H, frob); end if;
    ok, why, H := PBWSearch(Rm, n);
    if ok then return true, "pbw " cat why; end if;
    if n eq 3 and Nrows(Rm) eq 3 then
        ok, why := ATVNondegenerate(Rm);
        return ok, (ok select "atv_nondegenerate " else "atv_DEGENERATE_not_regular ") cat why;
    end if;
    ok, whyD := DegenSearch(Rm, n, L);
    if ok then return true, "degeneration " cat whyD; end if;
    swap := [ ((j-1) mod n) * n + (j-1) div n + 1 : j in [1..n^2] ];
    Rop := Matrix(BaseRing(Rm), Nrows(Rm), n^2, [ [ Rm[r, swap[j]] : j in [1..n^2] ] : r in [1..Nrows(Rm)] ]);
    fails := [];
    for op in [false, true] do
        for i in [1..n] do
            ok, why := OreTest(op select Rop else Rm, n, i, L);
            if ok then return true, Sprintf("x%o op=%o %o", i, op, why); end if;
            Append(~fails, Sprintf("x%o%o:%o", i, op select "op" else "", why));
        end for;
    end for;
    return false, Sprintf("{%o; %o}", whyD, Join(fails, " "));
end function;

if kverdict eq "NOT_PBW" or (RunOnCertified and kverdict eq "CERTIFIED_REGULAR") then
    Rb := EchelonForm(Mg);
    Rb := Submatrix(Rb, 1, 1, NRel, D^2);
    // Test D
    okD, whyD := DegenSearch(Rb, D, LamMax);
    printf "RTEST_D %o %o %o (%.1os)\n", label, okD select "CERTIFIED" else "FAIL", whyD, Realtime(tR);
    // Test O (A and A^op)
    swap := [ ((j-1) mod D) * D + (j-1) div D + 1 : j in [1..D^2] ];
    Rop := Matrix(Ft, NRel, D^2, [ [ Rb[r, swap[j]] : j in [1..D^2] ] : r in [1..NRel] ]);
    okO := false; whyO := [];
    for op in [false, true] do
        for i in [1..D] do
            ok, why := OreTest(op select Rop else Rb, D, i, LamMax);
            Append(~whyO, Sprintf("x%o%o:%o", i, op select "op" else "", why));
            if ok then okO := true; whyO := [ Sprintf("x%o op=%o %o", i, op, why) ]; break op; end if;
        end for;
    end for;
    printf "RTEST_O %o %o %o (%.1os)\n", label, okO select "CERTIFIED" else "FAIL", Join(whyO, " "), Realtime(tR);
    rverdict := okD select "CERTIFIED_REGULAR_BY_DEGENERATION" else
                (okO select "CERTIFIED_REGULAR_BY_ORE" else "NOT_PBW_NO_CERTIFICATE");
    if kverdict eq "CERTIFIED_REGULAR" then rverdict := "CERTIFIED_REGULAR"; end if;
else
    rverdict := kverdict;
end if;
printf "RVERDICT %o %o (%.1os, total %.1os)\n", label, rverdict, Realtime(tR), Realtime(t0);

// ---- stage NE tail: degree-1 NORMAL ELEMENT certificate.  Appended after stageK_tail.m and stageR_tail.m (their
// final quit; removed), so Mg, Ft, D, NRel, label, kverdict, InitialSpace, OreTest, CertReg, LamMax are available.
//
// Claim: let A = T(V)/(R) with H_{A^!} = (1+t)^D and A^! Frobenius at the generic point (the stage-K checks).  If at
// ONE point p of the family some z in V is normal in A_p (z V = V z in A_p,2) and, in a basis y_1..y_{D-1}, y_D = z,
// the torus degeneration with weight 1 on z, 0 on the y_a (lowest-weight parts, InitialSpace(R_p, D, [0,..,0,1])),
//   in_lam(R_p) = R_B + span{ z y_a - tau(y_a) z },   R_B = image of R_p in V'(x)V' (B = A_p/(z)),
// passes the Ore test for y_D (B regular of dim D-1, by ATV in dim 3, and tau an automorphism of B), then
// in_lam(R_p) = relations of B[z; tau], AS-regular, hence Koszul with H^! = (1+t)^D; by the Test D lemma
// (semicontinuity along the torus orbit closure) A_p is Koszul, and then the generic A is Koszul (semicontinuity
// again, H_{A^!} = (1+t)^D generically); with A^! Frobenius (Smith) the generic A is AS-regular.  No separate
// check that z is a non-zero-divisor is needed.
// The point p: every level of Ft = ...(K(s))(t) specialised at random integers (NESEED, NERANGE), as in
// stageKSp_tail.m.  Normal elements at p: the 5x5 minors of [pi(x_j z) (j = 1..D); pi(z x_i)] (pi: V(x)V -> V(x)V/R_p)
// for each i, a homogeneous ideal in the coordinates a of z; its prime components; each LINEAR component is sampled
// at random K-points (NETRIES), non-linear ones are reported (NE_NONRATIONAL, would need a field extension).
if not assigned NESEED then NESEED := 1; end if;
if not assigned NERANGE then NERANGE := 50; end if;
if not assigned NETRIES then NETRIES := 3; end if;
tN := Realtime();
SetSeed(NESEED);
w2 := func< a, b | (a-1)*D + b >;
function NESpecVals(L)
    vs := [* *];
    while Type(L) eq FldFunRat do
        Append(~vs, [ BaseRing(L)!Random([1..NERANGE]) : j in [1..Rank(L)] ]);
        L := BaseRing(L);
    end while;
    return vs, L;
end function;
nevals, KK := NESpecVals(Ft);
function NESpec(x)
    lev := 1;
    while Type(Parent(x)) eq FldFunRat do
        d := Evaluate(Denominator(x), nevals[lev]);
        error if d eq 0, "NE: specialisation hits a denominator (change NESEED)";
        x := Evaluate(Numerator(x), nevals[lev]) / d;
        lev +:= 1;
    end while;
    return KK!x;
end function;
neverdict := "NE_FAIL"; newhy := [];
if not (Type(KK) in {FldRat, FldNum, FldCyc, FldQuad}) then
    neverdict := "NE_SKIP"; Append(~newhy, Sprintf("field_type_%o", Type(KK)));
else
    RbN := EchelonForm(Mg);
    RbN := Submatrix(RbN, 1, 1, NRel, D^2);
    Rp := Matrix(KK, NRel, D^2, [ [ NESpec(RbN[i, j]) : j in [1..D^2] ] : i in [1..NRel] ]);
    assert Rank(Rp) eq NRel;
    Kq := KernelMatrix(Transpose(Rp));                   // rows w with Rp w^T = 0: pi(v) = v Kq^T
    nq := Nrows(Kq);
    PA := PolynomialRing(KK, D, "grevlex");
    // row vector of v(x)V(x)... in V(x)V as polynomials in a, then pi
    function PiRow(cfs)                                  // cfs: sequence of D^2 linear forms in PA
        return [ &+[ PA | cfs[j] * Kq[q, j] : j in [1..D^2] ] : q in [1..nq] ];
    end function;
    rowsVz := [];                                        // pi(x_j z), z = sum a_k x_k
    for j in [1..D] do
        cf := [ PA!0 : t in [1..D^2] ];
        for k in [1..D] do cf[w2(j, k)] +:= PA.k; end for;
        Append(~rowsVz, PiRow(cf));
    end for;
    gens := [];
    for i in [1..D] do
        cf := [ PA!0 : t in [1..D^2] ];
        for k in [1..D] do cf[w2(k, i)] +:= PA.k; end for;
        Mi := Matrix(PA, D+1, nq, rowsVz cat [ PiRow(cf) ]);
        gens cat:= Minors(Mi, D+1);
    end for;
    INE := ideal< PA | [ g : g in gens | g ne 0 ] >;
    printf "NE %o point %o; normal-element ideal: %o generators (%.1os)\n", label, Join([ Sprint(v) : v in &cat[ [ x : x in vv ] : vv in nevals ] ], ","), #Basis(INE), Realtime(tN);
    comps := (INE eq ideal< PA | 0 >) select [ INE ] else RadicalDecomposition(INE);
    comps := [ P : P in comps | Dimension(P) ge 1 ];    // projective points: affine dim >= 1
    printf "NE %o components (projdim:GB degrees): %o\n", label, Join([ Sprintf("%o:%o", Dimension(P) - 1, Join([ Sprint(TotalDegree(g)) : g in GroebnerBasis(P) ], ",")) : P in comps ], " ");
    found := false;
    for P in comps do
        GB := GroebnerBasis(P);
        if not forall{g : g in GB | TotalDegree(g) eq 1} then
            if Dimension(P) ne 1 then Append(~newhy, Sprintf("NE_NONRATIONAL(projdim %o)", Dimension(P) - 1)); continue; end if;
            // a projective point over an extension: chart PA.k = 1, adjoin the root, test there
            kc := [ k : k in [1..D] | not PA.k in P ][1];
            PAl := ChangeOrder(PA, "lex");
            Paff := ideal< PAl | [ PAl!g : g in GB ] cat [ PAl.kc - 1 ] >;
            GBl := GroebnerBasis(Paff);
            uni := [ g : g in GBl | #{ i : i in [1..D] | Degree(g, i) gt 0 } eq 1 ];
            f := UnivariatePolynomial(uni[#uni]);
            KE := Degree(f) eq 1 select KK else ext< KK | f >;
            VE := Variety(ChangeRing(Paff, KE));
            if #VE eq 0 then Append(~newhy, "NE_NONRATIONAL(no point over the extension)"); continue; end if;
            aE := Vector(KE, [ VE[1][k] : k in [1..D] ]);
            RpE := ChangeRing(Rp, KE);
            kk := [ k : k in [1..D] | aE[k] ne 0 ][1];
            Pm := Matrix(KE, D, D, [ [ (k eq j) select KE!1 else KE!0 : k in [1..D] ] : j in [1..D] | j ne kk ] cat [ Eltseq(aE) ]);
            Q := Pm^-1;
            Rnew := Matrix(KE, NRel, D^2, [ Eltseq(Transpose(Q) * Matrix(KE, D, D, [ RpE[r, j] : j in [1..D^2] ]) * Q) : r in [1..NRel] ]);
            In := InitialSpace(Rnew, D, [ 0 : j in [1..D-1] ] cat [ 1 ]);
            ok, why := OreTest(In, D, D, LamMax);
            if not ok then
                swap := [ ((j-1) mod D) * D + (j-1) div D + 1 : j in [1..D^2] ];
                Inop := Matrix(KE, Nrows(In), D^2, [ [ In[r, swap[j]] : j in [1..D^2] ] : r in [1..Nrows(In)] ]);
                ok, why2 := OreTest(Inop, D, D, LamMax);
                why := why cat " op:" cat why2;
            end if;
            Append(~newhy, Sprintf("z(deg %o ext)=[%o] %o", Degree(KE, KK), Join([ Sprint(c) : c in Eltseq(aE) ], ","), why));
            if ok then found := true; break P; end if;
            continue;
        end if;
        Lin := Matrix(KK, #GB, D, [ [ MonomialCoefficient(g, PA.k) : k in [1..D] ] : g in GB ]);
        Ker := KernelMatrix(Transpose(Lin));             // rows: basis of the linear space of z's
        for tr in [1..NETRIES] do
            cr := [ Random([-NERANGE..NERANGE]) : r in [1..Nrows(Ker)] ];   // one coefficient per kernel vector
            a := Vector(KK, [ &+[ KK | cr[r] * Ker[r, k] : r in [1..Nrows(Ker)] ] : k in [1..D] ]);
            if IsZero(a) then continue; end if;
            // check normality of z directly: pi(z V) in pi(V z)
            Mzz := Matrix(KK, D, nq, [ [ Evaluate(x, Eltseq(a)) : x in r ] : r in rowsVz ]);
            Mzv := Matrix(KK, D, nq, [ [ &+[ KK | a[k] * Kq[q, w2(k, i)] : k in [1..D] ] : q in [1..nq] ] : i in [1..D] ]);
            if Rank(VerticalJoin(Mzz, Mzv)) ne Rank(Mzz) then Append(~newhy, "z_not_normal(BUG)"); continue; end if;
            // pi(Vz) must have rank D (else z is a zero divisor in degree 1 -- not usable)
            Mz := Matrix(KK, D, nq, [ [ Evaluate(x, Eltseq(a)) : x in r ] : r in rowsVz ]);
            if Rank(Mz) lt D then Append(~newhy, "z_zero_divisor"); continue; end if;
            // basis y = Pm x: y_1..y_{D-1} standard vectors completing a, y_D = z
            kk := [ k : k in [1..D] | a[k] ne 0 ][1];
            Pm := Matrix(KK, D, D, [ [ (k eq j) select KK!1 else KK!0 : k in [1..D] ] : j in [1..D] | j ne kk ] cat [ Eltseq(a) ]);
            Q := Pm^-1;                                  // x = Q y
            Rnew := Matrix(KK, NRel, D^2, [ Eltseq(Transpose(Q) * Matrix(KK, D, D, [ Rp[r, j] : j in [1..D^2] ]) * Q) : r in [1..NRel] ]);
            In := InitialSpace(Rnew, D, [ 0 : j in [1..D-1] ] cat [ 1 ]);
            ok, why := OreTest(In, D, D, LamMax);
            if not ok then
                swap := [ ((j-1) mod D) * D + (j-1) div D + 1 : j in [1..D^2] ];
                Inop := Matrix(KK, Nrows(In), D^2, [ [ In[r, swap[j]] : j in [1..D^2] ] : r in [1..Nrows(In)] ]);
                ok, why2 := OreTest(Inop, D, D, LamMax);
                why := why cat " op:" cat why2;
            end if;
            Append(~newhy, Sprintf("z=[%o] %o", Join([ Sprint(c) : c in Eltseq(a) ], ","), why));
            if ok then found := true; break P; end if;
        end for;
    end for;
    if #comps eq 0 then Append(~newhy, "no_normal_element_of_degree_1"); end if;
    if found then neverdict := "CERTIFIED_REGULAR_BY_NORMAL"; end if;
end if;
printf "NETEST %o %o\n", label, Join(newhy, " | ");
printf "NEVERDICT %o %o (%.1os, total %.1os)\n", label, neverdict, Realtime(tN), Realtime(t0);
quit;
