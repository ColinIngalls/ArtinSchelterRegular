load "SolvePipeline.m";
DoHilbert := true;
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
GBQ := Gens;  // final1122: reduced GB over K does not finish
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
if false then  // final1122: method c) skipped (needs a GB)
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
// ---- Kodaira-Spencer tail (appended to a stage-C candidate job with DoHilbert := false,
// after the stage-K tail or on its own).  Exact, at the generic point over Ft.
// R = span of NRel independent rows r_i of the generic relation matrix Mg.
// T_A Gr(NRel, V(x)V) = Hom(R, V(x)V / R); lift phi_i := phi(r_i) in V(x)V, so
// Phi in Ft^(NRel*D^2), and Hom(R, R) (Phi_i in R) is the zero class.
//   Zt : Phi with the degree-3 flatness condition: for every syzygy
//        sum sig_ic r_i (x) x_c + sum sig'_ia x_a (x) r_i = 0 (in V^3), the element
//        sum sig_ic phi_i (x) x_c + sum sig'_ia x_a (x) phi_i lies in I_3 = R V + V R.
//        Z = Zt / Hom(R,R) = HH^2(A)_0 cocycles (Koszul complex; contains T_A M_D,
//        the tangent space to {H_A = 1/(1-t)^D} -- flatness in degree 3 is necessary).
//   B  : trivial deformations, delta in gl(V) acting as a derivation: Phi_i = delta(r_i).
//   KS : derivatives d r_i / d tau for every parameter tau of the family (the Ft
//        variables, and the stratum parameters s_j when they live in the base field).
// HH2 = dim Z - dim B, KS rank = dim(B + KS) - dim B (all mod Hom(R,R)).
// KS surjective (dim(B+KS) = dim Z) => GL(V).family is dense in an irreducible
// component of {H_A = 1/(1-t)^D} (A is then a smooth point of it): COMPONENT.
// Otherwise NOT_COMPONENT_TANGENT (tangent space bigger than the family; the
// family may still be a component if M_D is non-reduced/singular there).
tS := Realtime();
w2 := func< a, b | (a-1)*D + b >;
w3 := func< a, b, cc | ((a-1)*D + (b-1))*D + cc >;
// independent rows of Mg
sel := []; Msel := ZeroMatrix(Ft, 0, D^2);
for i in [1..NR] do
    M2 := VerticalJoin(Msel, Submatrix(Mg, i, 1, 1, D^2));
    if Rank(M2) gt #sel then Append(~sel, i); Msel := M2; end if;
    if #sel eq NRel then break; end if;
end for;
rr := [ [ Msel[i, j] : j in [1..D^2] ] : i in [1..NRel] ];
// I_3 spanning set, annihilator L3 (rows l with l . v = 0 on I_3) and syzygies
S3 := ZeroMatrix(Ft, 2*NRel*D, D^3);
row := 0; sidx := [];   // sidx[row] = <i, c, right?>
for i in [1..NRel] do for cc in [1..D] do
    row +:= 1; Append(~sidx, <i, cc, true>);      // r_i (x) x_cc
    for a, b in [1..D] do S3[row, w3(a, b, cc)] +:= rr[i][w2(a, b)]; end for;
end for; end for;
for i in [1..NRel] do for a in [1..D] do
    row +:= 1; Append(~sidx, <i, a, false>);      // x_a (x) r_i
    for b, cc in [1..D] do S3[row, w3(a, b, cc)] +:= rr[i][w2(b, cc)]; end for;
end for; end for;
L3 := KernelMatrix(Transpose(S3));                // Nrows = dim A_3
Syz := KernelMatrix(S3);                          // rows sigma with sigma . S3 = 0
printf "KS %o dimA3=%o syzygies=%o (%.1os)\n", label, Nrows(L3), Nrows(Syz), Realtime(tS);
// linear map Phi -> conditions: for unknown (i, (p,q)) and syzygy s, the contribution
// sum over rows of sidx with index i of sigma * L3(e_pq (x) x_c  or  x_a (x) e_pq)
nU := NRel * D^2; nL := Nrows(L3);
Mcond := ZeroMatrix(Ft, nU, Nrows(Syz) * nL);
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
// Hom(R,R), B, KS as vectors in Ft^nU
vec := func< phis | &cat phis >;
zero16 := [ Ft!0 : j in [1..D^2] ];
HomRR := [ vec([ k eq i select rr[j] else zero16 : k in [1..NRel] ]) : i, j in [1..NRel] ];
Bv := [];
for p, q in [1..D] do    // delta: x_q -> x_p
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
    Append(~Bv, vec(phis));
end for;
// derivatives: Ft variables, plus the stratum parameters s_j if they sit in the base field F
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
KSv := [ vec([ [ dd(rr[i][j]) : j in [1..D^2] ] : i in [1..NRel] ]) : dd in derivs ];
rH := Rank(Matrix(Ft, HomRR));
rB := Rank(Matrix(Ft, HomRR cat Bv)) - rH;
rBK := #KSv eq 0 select rB else Rank(Matrix(Ft, HomRR cat Bv cat KSv)) - rH;
dimZ := dimZt - rH;
ksv := rBK eq dimZ select "COMPONENT" else (rBK gt dimZ select "KS_ERROR" else "NOT_COMPONENT_TANGENT");
printf "KSVERDICT %o %o HH2=%o KSrank=%o params=%o dimZ=%o dimB=%o homRR=%o (%.1os)\n",
    label, ksv, dimZ - rB, rBK - rB, #KSv, dimZ, rB, rH, Realtime(tS);
quit;
