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
