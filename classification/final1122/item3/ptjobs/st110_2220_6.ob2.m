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
// ---- second-order obstruction tail for POSITIVE-DIMENSIONAL families (appended to the stage-C part of a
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
KSv := [ &cat[ [ KK!MgV[sel[i], j] : j in [1..D^2] ] : i in [1..NRel] ] : MgV in TangentMgs ];  // final1122: tangent space at the point
S3, L3, Syz, Zt, HomRR, Bv, rH, rB := TangentData(rr, KK);
dimZ := Nrows(Zt) - rH;
spec := Spec; nt := #derivs;
printf "OB2POINT %o dimA3=%o syz=%o dimZ=%o dimB=%o homRR=%o HH2=%o (expected HH2=%o KSrank=%o) (%.1os)\n",
    label, Nrows(L3), Nrows(Syz), dimZ, rB, rH, dimZ - rB, OBEXP_HH2, OBEXP_KS, Realtime(tO);
if Nrows(L3) ne 20 then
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
if false then printf "OB2VERDICT %o BAD_POINT (KS rank %o at the point, expected %o)\n", label, rHM - rH - rB, OBEXP_KS; quit; end if;
if h eq 0 then printf "OB2VERDICT %o COMPONENT (no extra direction)\n", label; quit; end if;
// OB2STRAT: do the extra directions stay in the stratum?  Ambient tangent of the stratum at R: the derivatives of
// Mg(c, s) = sum_Entries c_k eta^a (eta_i = z^E_i prod_j s_j^P_j[i]) along every c_k and s_j (selected rows sel),
// + B + Hom(R,R).  An algebra near R whose Nakayama automorphism lies in the stratum's family is GL-conjugate (by g
// near 1) to some Mg(c', s'), so a tangent direction of Z outside this space LEAVES the stratum at first order.
if assigned OB2STRAT and OB2STRAT then
    etaP := [ Spec(etaF[i]) : i in [1..D] ];
    ptP := [ Spec(pt[k]) : k in [1..NC] ];
    sP := [ Spec(sImg[j]) : j in [1..m] ];
    dM := [ ZeroMatrix(KK, NR, D^2) : k in [1..NC + m] ];
    for tt in Entries do
        mon := &*[ etaP[i]^tt[4][i] : i in [1..D] ];
        dM[tt[3]][tt[1], tt[2]] +:= mon;
        for j in [1..m] do
            wj := &+[ tt[4][i] * P[j][i] : i in [1..D] ];
            if wj ne 0 then dM[NC + j][tt[1], tt[2]] +:= ptP[tt[3]] * wj * mon / sP[j]; end if;
        end for;
    end for;
    // sanity: Mg at the point has the selected rows rr
    MgP := ZeroMatrix(KK, NR, D^2);
    for tt in Entries do MgP[tt[1], tt[2]] +:= ptP[tt[3]] * &*[ etaP[i]^tt[4][i] : i in [1..D] ]; end for;
    assert forall{ i : i in [1..NRel] | [ MgP[sel[i], j] : j in [1..D^2] ] eq rr[i] };
    Amb := [ &cat[ [ dM[k][sel[i], j] : j in [1..D^2] ] : i in [1..NRel] ] : k in [1..NC + m] ];
    AM := Matrix(KK, HomRR cat Bv cat Amb); rA := Rank(AM);
    rAK := Rank(Matrix(KK, HomRR cat Bv cat Amb cat KSv));
    rZA := Rank(ZM) + rA - Rank(VerticalJoin(ZM, AM));          // dim (Z cap ambient)
    printf "OB2STRAT %o dimZ(incl Hom)=%o dimH=%o dim(Z cap stratum)=%o -> extra in stratum %o, leaving %o (KS in ambient: %o; ambient dim %o)\n",
        label, Rank(ZM), #Hb, rZA, rZA - #Hb, Rank(ZM) - rZA, rAK eq rA, rA;
    // which coordinate directions: for each extra direction e_i, is it in the ambient
    for i in [1..h] do
        inA := Rank(VerticalJoin(AM, Matrix(KK, 1, nU, ext[i]))) eq rA;
        printf "OB2STRATDIR %o e%o in stratum ambient: %o\n", label, i, inA;
    end for;
    if not (assigned OB2NAK and OB2NAK) and assigned OB2STRATONLY and OB2STRATONLY then quit; end if;
end if;
// OB2NAK: first-order change of the Nakayama automorphism along each extra direction.  w spans
// W4 = R(x)V(x)V cap V(x)R(x)V cap V(x)V(x)R (the twisted superpotential); sigma solves
// sum_d sigma[e,d] w[a,b,c,d] = w[e,a,b,c]  ("(sigma(x)1(x)1(x)1)(rot w) = w", rot = last letter to the front).
// Along R + eps*e (e tangent, flat in degree 4): w = w0 + eps*w1, sigma = sigma0 + eps*sigma1 (linear systems).
// sigma1 matters modulo [gl, sigma0] (GL gauge) and the stratum's own eta-directions; within each eigenspace of
// sigma0 its block is gauge invariant: scalar = eigenvalue moves, non-scalar semisimple = eigenvalues split,
// nilpotent = Nakayama becomes NON-SEMISIMPLE (invisible to the diagonal strata).
w4i := func< a, b, c, d | (((a-1)*D + (b-1))*D + (c-1))*D + d >;
function PosMat(rows, pos, L)          // rows of: r_i placed at tensor positions (pos, pos+1) of V^(x)4
    M := ZeroMatrix(L, NRel * D^2, D^4); rw := 0;
    for i in [1..NRel] do for u, v in [1..D] do
        rw +:= 1;
        for a, b in [1..D] do
            x := rows[i][w2(a, b)];
            if x eq 0 then continue; end if;
            idx := pos eq 1 select w4i(a, b, u, v) else (pos eq 2 select w4i(u, a, b, v) else w4i(u, v, a, b));
            M[rw, idx] +:= x;
        end for;
    end for; end for;
    return M;
end function;
function SigmaSys(w)
    M := ZeroMatrix(KK, D^2, D^4);
    for e, d in [1..D] do for a, b, c in [1..D] do
        x := w[w4i(a, b, c, d)]; if x ne 0 then M[(e-1)*D + d, w4i(e, a, b, c)] +:= x; end if;
    end for; end for;
    return M;
end function;
if assigned OB2NAK and OB2NAK then
    A0 := [ PosMat(rr, k, KK) : k in [1..3] ];
    nb := Nrows(A0[1]);
    // W4: c1 A1 = c2 A2 = c3 A3
    BigW := ZeroMatrix(KK, 3*nb, 2*D^4);
    InsertBlock(~BigW, A0[1], 1, 1); InsertBlock(~BigW, A0[1], 1, D^4 + 1);
    InsertBlock(~BigW, -A0[2], nb + 1, 1); InsertBlock(~BigW, -A0[3], 2*nb + 1, D^4 + 1);
    Kw := KernelMatrix(BigW);
    W4 := Rowspace(Matrix(KK, Nrows(Kw), D^4, [ Eltseq(ColumnSubmatrix(RowSubmatrix(Kw, i, 1), 1, nb) * A0[1]) : i in [1..Nrows(Kw)] ]));
    printf "OB2NAK %o dim W4 = %o\n", label, Dimension(W4);
    if Dimension(W4) ne 1 then printf "OB2NAKVERDICT %o NO_SUPERPOTENTIAL\n", label; quit; end if;
    w0 := Eltseq(Basis(W4)[1]);
    // sigma from w: unknowns sigma[e,d] (index (e-1)*D + d), equations (e,a,b,c)
    SM := SigmaSys(w0);
    ok0, sg0 := IsConsistent(SM, Matrix(KK, 1, D^4, w0));
    if not ok0 then printf "OB2NAKVERDICT %o NO_TWISTED_CYCLIC (convention?)\n", label; quit; end if;
    sigma0 := Matrix(KK, D, D, Eltseq(sg0));
    printf "OB2NAK %o sigma0 = %o (diagonal: %o)\n", label, Eltseq(sigma0), IsDiagonal(sigma0);
    ev := [ sigma0[i, i] : i in [1..D] ];
    groups := [ [ j : j in [1..D] | ev[j] eq x ] : x in Setseq(Set(ev)) ];
    // stratum eta-directions (diagonal, in sigma coordinates): d sigma0_ii / d s_j, sigma0_ii = c * eta_i^(+-1)
    for i in [1..h] do
        e := ext[i]; erows := toRows(e);
        A1 := [ PosMat(erows, k, KK) : k in [1..3] ];
        ck0 := [];
        for k in [1..3] do ok, x := IsConsistent(A0[k], Matrix(KK, 1, D^4, w0)); assert ok; Append(~ck0, x); end for;
        // unknowns (w1 | c11 | c21 | c31): w1 - ck1 A0[k] = ck0 A1[k]
        Mx := ZeroMatrix(KK, D^4 + 3*nb, 3*D^4); rh := ZeroMatrix(KK, 1, 3*D^4);
        for k in [1..3] do
            InsertBlock(~Mx, IdentityMatrix(KK, D^4), 1, (k-1)*D^4 + 1);
            InsertBlock(~Mx, -A0[k], D^4 + (k-1)*nb + 1, (k-1)*D^4 + 1);
            InsertBlock(~rh, ck0[k] * A1[k], 1, (k-1)*D^4 + 1);
        end for;
        ok1, sol := IsConsistent(Mx, rh);
        if not ok1 then printf "OB2NAK %o e%o: superpotential does not lift (not flat in degree 4 at first order)\n", label, i; continue; end if;
        w1 := Eltseq(ColumnSubmatrix(sol, 1, D^4));
        rhs1 := Matrix(KK, 1, D^4, w1) - sg0 * SigmaSys(w1);
        ok2, sg1 := IsConsistent(SM, rhs1);
        if not ok2 then printf "OB2NAK %o e%o: sigma does not lift\n", label, i; continue; end if;
        sigma1 := Matrix(KK, D, D, Eltseq(sg1));
        printf "OB2NAK %o e%o sigma1 = %o\n", label, i, Eltseq(sigma1);
        for g in groups do
            blk := Matrix(KK, #g, #g, [ sigma1[a, b] : b in g, a in g ]);
            Nb := blk - ScalarMatrix(KK, #g, Trace(blk)/#g);
            if IsZero(blk) then kind := "zero";
            elif IsZero(Nb) then kind := "scalar (eigenvalue moves)";
            elif IsZero(Nb^#g) then kind := "scalar + NILPOTENT (Nakayama non-semisimple at first order)";
            else kind := "non-scalar (eigenvalues split)"; end if;
            printf "OB2NAKBLOCK %o e%o eigenvalue %o indices %o: block %o -> %o\n", label, i, ev[g[1]], g, Eltseq(blk), kind;
            cp := CharacteristicPolynomial(blk);
            rts := Roots(cp);
            printf "OB2NAKMU %o e%o lambda=%o idx=%o charpoly=%o roots=%o\n", label, i, ev[g[1]], g, Eltseq(cp), [ <r[1], r[2]> : r in rts ];
        end for;
        // surviving atoms at first order: a in T with sum_i a_i delta_i = 0, delta_i = d(lambda_i)/lambda_i, for every
        // assignment of the block eigenvalues (roots of the block charpoly, over a splitting field) to the indices
        if assigned ATOMS then
            L := KK; rootsG := [];
            for g in groups do
                blk := Matrix(KK, #g, #g, [ sigma1[a, b] : b in g, a in g ]);
                cp := CharacteristicPolynomial(blk);
                if &+[ Integers() | r[2] : r in Roots(cp) ] ne #g then L := SplittingField(PolynomialRing(L)!cp); end if;
            end for;
            for g in groups do
                blk := Matrix(KK, #g, #g, [ sigma1[a, b] : b in g, a in g ]);
                rs := &cat[ [ L!r[1] : k in [1..r[2]] ] : r in Roots(PolynomialRing(L)!CharacteristicPolynomial(blk)) ];
                assert #rs eq #g;
                Append(~rootsG, [ x / L!ev[g[1]] : x in rs ]);
            end for;
            assigns := [ [] ];
            for gi in [1..#groups] do
                assigns := [ a cat [ <groups[gi][k], rootsG[gi][p[k]]> : k in [1..#groups[gi]] ] : p in Permutations({1..#groups[gi]}), a in assigns ];
            end for;
            Tsets := {};
            for asg in assigns do
                delta := [ L!0 : k in [1..D] ];
                for pr in asg do delta[pr[1]] := pr[2]; end for;
                Include(~Tsets, [ a : a in ATOMS | &+[ a[k] * delta[k] : k in [1..D] ] eq 0 ]);
            end for;
            for Tp in Tsets do printf "OB2ATOMS %o e%o surviving %o of %o: %o\n", label, i, #Tp, #ATOMS, Tp; end for;
            // eigenbasis of the first-order splitting (for stage U with UBASIS): columns = eigenvectors of the sigma1
            // blocks (unit vectors on singleton eigenvalues); printed C = B^-1 (x_d = sum_k C[k,d] y_k), only over KK
            // (over the splitting field L of the block charpolys; L = KK when they split)
            Bm := ZeroMatrix(L, D, D); col := 0; okB := true;
            for g in groups do
                blk := Matrix(L, #g, #g, [ L!sigma1[a, b] : b in g, a in g ]);
                if #g eq 1 then col +:= 1; Bm[g[1], col] := 1; continue; end if;
                for r in Roots(CharacteristicPolynomial(blk)) do
                    Ev := Basis(Kernel(Transpose(blk - r[1] * IdentityMatrix(L, #g))));   // column eigenvectors
                    if #Ev ne r[2] then okB := false; end if;
                    for v in Ev do col +:= 1; for a in [1..#g] do Bm[g[a], col] := v[a]; end for; end for;
                end for;
            end for;
            if okB and col eq D and Rank(Bm) eq D then
                printf "OB2UBASIS %o e%o %o (absolute field degree %o)\n", label, i, Eltseq(Bm^-1), AbsoluteDegree(L);
                if assigned OB2SETUBASIS and OB2SETUBASIS and i eq 1 then UBASIS := Bm^-1; UFIELD := L; end if;
            else printf "OB2UBASIS %o e%o NONE (block not diagonalisable)\n", label, i; end if;
        end if;
    end for;
    if not (assigned OB2SETUBASIS and OB2SETUBASIS) then quit; end if;
end if;
// ---- end of NAK block (make_stageU_ub2.py cuts here)
// sigma1(v): particular solution of sigma1_s S3 = - sigma_s S3(v), for each s (linear in v via basis vectors)
Pu := [];
for u in [1..nU] do ph := [ [ KK!0 : j in [1..D^2] ] : i in [1..NRel] ]; ph[(u-1) div D^2 + 1][(u-1) mod D^2 + 1] := 1; Append(~Pu, Syz * BuildS3(ph, KK)); end for;
SyzS3 := func< v | &+[ Parent(Pu[1]) | v[u] * Pu[u] : u in [1..nU] | v[u] ne 0 ] >;   // rows s: sigma_s S3(v)
function Sigma1(v)
    P := SyzS3(v);
    out := [];
    for s in [1..ns] do
        ok, x := IsConsistent(S3, -RowSubmatrix(P, s, 1));
        error if not ok, "Sigma1: direction not tangent";
        Append(~out, x);
    end for;
    return out;
end function;
// order-2 operator: unknowns (phi2 | sigma2_1..sigma2_ns), equations ns*nc
A0 := ZeroMatrix(KK, nU + ns*nr, ns*nc);
for u in [1..nU] do for s in [1..ns] do for c in [1..nc] do if Pu[u][s, c] ne 0 then A0[u, (s-1)*nc + c] := Pu[u][s, c]; end if; end for; end for; end for;
for s in [1..ns] do InsertBlock(~A0, S3, nU + (s-1)*nr + 1, (s-1)*nc + 1); end for;
Ob := function(v, s1)                    // the class representative - sigma1_s(v) S3(v), as a 1 x ns*nc row
    S3v := BuildS3(toRows(v), KK); r := ZeroMatrix(KK, 1, ns*nc);
    for s in [1..ns] do InsertBlock(~r, -s1[s] * S3v, 1, (s-1)*nc + 1); end for;
    return r;
end function;
// check the vanishing ob(k) = 0 for random k in H
for trial in [1..2] do
    k := Eltseq(&+[ KK!Random([-OBRANGE..OBRANGE]) * Vector(KK, w) : w in Hb ]);
    okk := IsConsistent(A0, Ob(k, Sigma1(k)));
    printf "OB2CHECK %o ob(random k in H)=0: %o\n", label, okk;
    if not okk then printf "OB2VERDICT %o CHECK_FAILED (a direction of H is obstructed: point not smooth on the family image?)\n", label; quit; end if;
end for;
s1H := [ Sigma1(w) : w in Hb ];
S3H := [ BuildS3(toRows(w), KK) : w in Hb ];
TestDir := function(e)
    s1e := Sigma1(e); S3e := BuildS3(toRows(e), KK);
    By := ZeroMatrix(KK, #Hb, ns*nc);
    for j in [1..#Hb] do for s in [1..ns] do
        InsertBlock(~By, s1e[s] * S3H[j] + s1H[j][s] * S3e, j, (s-1)*nc + 1);
    end for; end for;
    return IsConsistent(VerticalJoin(A0, By), Ob(e, s1e));
end function;
dirs := [ <"e" cat IntegerToString(i), ext[i]> : i in [1..h] ];
if h ge 2 then
    for r in [1..OB2RAND] do
        Append(~dirs, <"rand" cat IntegerToString(r), Eltseq(&+[ KK!Random([-OBRANGE..OBRANGE]) * Vector(KK, ext[i]) : i in [1..h] ])>);
    end for;
end if;
nobs := 0;
for d in dirs do
    ok := TestDir(d[2]);
    printf "OB2DIR %o %o: %o\n", label, d[1], ok select "UNOBSTRUCTED_ORDER2" else "OBSTRUCTED_ORDER2";
    if not ok then nobs +:= 1; end if;
end for;
verd := nobs eq #dirs select (h eq 1 select "OBSTRUCTED_ORDER2 -> MAXIMAL (closure is a component)" else "OBSTRUCTED_ORDER2_PARTIAL (all tested directions)")
        else (nobs eq 0 select "UNOBSTRUCTED_ORDER2" else "MIXED");
printf "OB2VERDICT %o %o extra=%o HH2=%o KSrank=%o (%.1os)\n", label, verd, h, dimZ - rB, rHM - rH - rB, Realtime(tO);

quit;
