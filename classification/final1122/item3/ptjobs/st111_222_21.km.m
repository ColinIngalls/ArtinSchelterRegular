load "SolvePipeline.m";
DoHilbert := false;
D := 4; NR := 16; NRel := 6;
StratumId := 111; Combo := "222"; CompId := 21;
N := 8; E := [3, 7, 7, 1]; P := []; NC := 17;
Words := [[3, 4, 3, 4],[3, 3, 4, 4],[2, 4, 2, 4],[2, 3, 4, 4],[2, 4, 3, 4],[2, 4, 4, 3],[2, 2, 4, 4],[1, 3, 3, 3],[1, 2, 3, 3],[1, 3, 2, 3],[1, 3, 3, 2],[1, 2, 2, 3],[1, 2, 3, 2],[1, 3, 2, 2],[1, 2, 2, 2],[1, 1, 1, 3],[1, 1, 1, 2]];
Entries := [<12,15,1,[0, 0, 0, 0]>,<15,12,1,[0, 0, 0, 1]>,<12,12,2,[0, 0, 0, 0]>,<16,11,2,[0, 0, 0, 1]>,<15,15,2,[0, 0, 0, 2]>,<11,16,2,[0, 0, 1, 2]>,<8,14,3,[0, 0, 0, 0]>,<14,8,3,[0, 0, 0, 1]>,<8,12,4,[0, 0, 0, 0]>,<16,7,4,[0, 0, 0, 1]>,<15,14,4,[0, 0, 0, 2]>,<10,16,4,[0, 0, 1, 2]>,<8,15,5,[0, 0, 0, 0]>,<15,8,5,[0, 0, 0, 1]>,<12,14,5,[0, 0, 1, 1]>,<14,12,5,[0, 0, 1, 2]>,<7,16,6,[0, 0, 0, 0]>,<12,8,6,[0, 0, 1, 0]>,<16,10,6,[0, 0, 1, 1]>,<14,15,6,[0, 0, 1, 2]>,<8,8,7,[0, 0, 0, 0]>,<16,6,7,[0, 0, 0, 1]>,<14,14,7,[0, 0, 0, 2]>,<6,16,7,[0, 1, 0, 2]>,<3,11,8,[0, 0, 0, 0]>,<11,3,8,[0, 0, 1, 0]>,<11,9,8,[0, 0, 2, 0]>,<9,11,8,[0, 0, 3, 0]>,<3,7,9,[0, 0, 0, 0]>,<11,2,9,[0, 0, 1, 0]>,<10,9,9,[0, 0, 2, 0]>,<5,11,9,[0, 1, 2, 0]>,<3,10,10,[0, 0, 0, 0]>,<10,3,10,[0, 0, 1, 0]>,<7,9,10,[0, 1, 1, 0]>,<9,7,10,[0, 1, 2, 0]>,<2,11,11,[0, 0, 0, 0]>,<7,3,11,[0, 1, 0, 0]>,<11,5,11,[0, 1, 1, 0]>,<9,10,11,[0, 1, 2, 0]>,<3,6,12,[0, 0, 0, 0]>,<10,2,12,[0, 0, 1, 0]>,<6,9,12,[0, 1, 1, 0]>,<5,7,12,[0, 2, 1, 0]>,<2,7,13,[0, 0, 0, 0]>,<7,2,13,[0, 1, 0, 0]>,<10,5,13,[0, 1, 1, 0]>,<5,10,13,[0, 2, 1, 0]>,<2,10,14,[0, 0, 0, 0]>,<6,3,14,[0, 1, 0, 0]>,<7,5,14,[0, 2, 0, 0]>,<9,6,14,[0, 2, 1, 0]>,<2,6,15,[0, 0, 0, 0]>,<6,2,15,[0, 1, 0, 0]>,<6,5,15,[0, 2, 0, 0]>,<5,6,15,[0, 3, 0, 0]>,<3,1,16,[0, 0, 0, 0]>,<9,1,16,[0, 0, 1, 0]>,<1,9,16,[1, 0, 1, 0]>,<1,3,16,[2, 0, 1, 0]>,<2,1,17,[0, 0, 0, 0]>,<5,1,17,[0, 1, 0, 0]>,<1,5,17,[1, 1, 0, 0]>,<1,2,17,[2, 1, 0, 0]>];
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
Gens := [ R | c[17], c[16], c[13]*c[14]-c[11]*c[15], c[12]*c[14]-c[10]*c[15], c[9]*c[14]-c[8]*c[15], c[12]*c[13]-c[9]*c[15], c[10]*c[13]-c[8]*c[15], c[11]*c[12]-c[8]*c[15], c[10]*c[11]-c[8]*c[14], c[9]*c[11]-c[8]*c[13], c[9]*c[10]-c[8]*c[12], c[7]*c[10]+z^3*c[6]*c[12]-c[4]*c[14]+c[2]*c[15], c[7]*c[8]+z^3*c[6]*c[9]-c[4]*c[11]+c[2]*c[13], c[3]*c[4]-z^3*c[3]*c[6]-2*c[5]*c[7], c[1]*c[4]-2*c[2]*c[5]-z^3*c[1]*c[6], c[2]*c[3]-c[1]*c[7], c[1]*c[3]-c[5]^2+c[4]*c[6]-z*c[2]*c[7], c[7]*c[13]^2-c[4]*c[13]*c[15]+z^3*c[6]*c[13]*c[15]+c[2]*c[15]^2, c[3]*c[13]^2-2*c[5]*c[13]*c[15]+c[1]*c[15]^2, c[7]*c[11]*c[13]-c[4]*c[11]*c[15]+z^3*c[6]*c[11]*c[15]+c[2]*c[14]*c[15], c[3]*c[11]*c[13]-2*c[5]*c[11]*c[15]+c[1]*c[14]*c[15], c[7]*c[9]*c[13]-c[4]*c[9]*c[15]+z^3*c[6]*c[9]*c[15]+c[2]*c[12]*c[15], c[6]*c[9]*c[13]+z*c[4]*c[11]*c[13]-z*c[2]*c[13]^2-z*c[4]*c[8]*c[15]-c[6]*c[8]*c[15]+z*c[2]*c[10]*c[15], c[3]*c[9]*c[13]-2*c[5]*c[9]*c[15]+c[1]*c[12]*c[15], c[3]*c[8]*c[13]-2*c[5]*c[8]*c[15]+c[1]*c[10]*c[15], c[7]*c[11]^2-c[4]*c[11]*c[14]+z^3*c[6]*c[11]*c[14]+c[2]*c[14]^2, c[4]*c[11]^2-z^3*c[6]*c[8]*c[13]-c[2]*c[11]*c[13]-c[4]*c[8]*c[14]+z^3*c[6]*c[8]*c[14]+c[2]*c[10]*c[14], c[3]*c[11]^2-2*c[5]*c[11]*c[14]+c[1]*c[14]^2, c[3]*c[8]*c[11]-2*c[5]*c[8]*c[14]+c[1]*c[10]*c[14], c[7]*c[9]^2-c[4]*c[9]*c[12]+z^3*c[6]*c[9]*c[12]+c[2]*c[12]^2, c[6]*c[9]^2-z*c[4]*c[8]*c[12]-c[6]*c[8]*c[12]+z*c[2]*c[10]*c[12]+z*c[4]*c[8]*c[13]-z*c[2]*c[9]*c[13], c[3]*c[9]^2-2*c[5]*c[9]*c[12]+c[1]*c[12]^2, c[6]*c[8]*c[9]-z*c[4]*c[8]*c[10]-c[6]*c[8]*c[10]+z*c[2]*c[10]^2+z*c[4]*c[8]*c[11]-z*c[2]*c[8]*c[13], c[3]*c[8]*c[9]-2*c[5]*c[8]*c[12]+c[1]*c[10]*c[12], c[3]*c[8]^2-2*c[5]*c[8]*c[10]+c[1]*c[10]^2, c[4]*c[5]^2-c[4]^2*c[6]-z^3*c[5]^2*c[6]+z^3*c[4]*c[6]^2+z*c[2]*c[4]*c[7]-2*c[1]*c[5]*c[7]+c[2]*c[6]*c[7], c[2]*c[5]^2-c[2]*c[4]*c[6]-c[1]^2*c[7]+z*c[2]^2*c[7], c[4]*c[8]*c[10]*c[14]-z^3*c[6]*c[8]*c[10]*c[14]-c[2]*c[10]^2*c[14]-c[4]*c[8]*c[11]*c[14]+z^3*c[6]*c[8]^2*c[15]+c[2]*c[8]*c[11]*c[15], c[5]^2*c[13]^2-c[4]*c[6]*c[13]^2+z*c[2]*c[4]*c[13]*c[15]-2*c[1]*c[5]*c[13]*c[15]+c[2]*c[6]*c[13]*c[15]+c[1]^2*c[15]^2-z*c[2]^2*c[15]^2, c[5]^2*c[11]*c[13]-c[4]*c[6]*c[11]*c[13]+z*c[2]*c[4]*c[11]*c[15]-2*c[1]*c[5]*c[11]*c[15]+c[2]*c[6]*c[11]*c[15]+c[1]^2*c[14]*c[15]-z*c[2]^2*c[14]*c[15], c[5]^2*c[9]*c[13]+z*c[4]^2*c[11]*c[13]-z*c[2]*c[4]*c[13]^2-z*c[4]^2*c[8]*c[15]-c[4]*c[6]*c[8]*c[15]+z*c[2]*c[4]*c[9]*c[15]-2*c[1]*c[5]*c[9]*c[15]+c[2]*c[6]*c[9]*c[15]+z*c[2]*c[4]*c[10]*c[15]+c[1]^2*c[12]*c[15]-z*c[2]^2*c[12]*c[15], c[5]^2*c[8]*c[13]-c[4]*c[6]*c[8]*c[13]+z*c[2]*c[4]*c[8]*c[15]-2*c[1]*c[5]*c[8]*c[15]+c[2]*c[6]*c[8]*c[15]+c[1]^2*c[10]*c[15]-z*c[2]^2*c[10]*c[15], c[5]^2*c[11]^2-z^3*c[6]^2*c[8]*c[13]-c[2]*c[6]*c[11]*c[13]-c[4]*c[6]*c[8]*c[14]+z^3*c[6]^2*c[8]*c[14]+c[2]*c[6]*c[10]*c[14]+z*c[2]*c[4]*c[11]*c[14]-2*c[1]*c[5]*c[11]*c[14]+c[2]*c[6]*c[11]*c[14]+c[1]^2*c[14]^2-z*c[2]^2*c[14]^2, c[2]*c[5]*c[11]^2+(1/2)*z^3*c[1]*c[6]*c[11]^2-(1/2)*z^3*c[1]*c[6]*c[8]*c[13]-(1/2)*c[1]*c[2]*c[11]*c[13]-c[2]*c[5]*c[8]*c[14]+(1/2)*c[1]*c[2]*c[10]*c[14], c[5]^2*c[8]*c[11]-c[4]*c[6]*c[8]*c[11]+z*c[2]*c[4]*c[8]*c[14]-2*c[1]*c[5]*c[8]*c[14]+c[2]*c[6]*c[8]*c[14]+c[1]^2*c[10]*c[14]-z*c[2]^2*c[10]*c[14], c[4]*c[8]*c[10]^2-z^3*c[6]*c[8]*c[10]^2-c[2]*c[10]^3+z^3*c[6]*c[8]^2*c[12]-c[4]*c[8]^2*c[14]+c[2]*c[8]^2*c[15], c[5]^2*c[9]^2-z*c[4]^2*c[8]*c[12]-c[4]*c[6]*c[8]*c[12]+z*c[2]*c[4]*c[9]*c[12]-2*c[1]*c[5]*c[9]*c[12]+c[2]*c[6]*c[9]*c[12]+z*c[2]*c[4]*c[10]*c[12]+c[1]^2*c[12]^2-z*c[2]^2*c[12]^2+z*c[4]^2*c[8]*c[13]-z*c[2]*c[4]*c[9]*c[13], c[5]^2*c[8]*c[9]-z*c[4]^2*c[8]*c[10]-c[4]*c[6]*c[8]*c[10]+z*c[2]*c[4]*c[10]^2+z*c[4]^2*c[8]*c[11]+z*c[2]*c[4]*c[8]*c[12]-2*c[1]*c[5]*c[8]*c[12]+c[2]*c[6]*c[8]*c[12]+c[1]^2*c[10]*c[12]-z*c[2]^2*c[10]*c[12]-z*c[2]*c[4]*c[8]*c[13], c[5]^2*c[8]^2-c[4]*c[6]*c[8]^2+z*c[2]*c[4]*c[8]*c[10]-2*c[1]*c[5]*c[8]*c[10]+c[2]*c[6]*c[8]*c[10]+c[1]^2*c[10]^2-z*c[2]^2*c[10]^2, c[2]*c[5]*c[8]*c[10]*c[14]-(1/2)*c[1]*c[2]*c[10]^2*c[14]-c[2]*c[5]*c[8]*c[11]*c[14]-(1/2)*z^3*c[1]*c[6]*c[8]*c[11]*c[14]+(1/2)*z^3*c[1]*c[6]*c[8]^2*c[15]+(1/2)*c[1]*c[2]*c[8]*c[11]*c[15], c[1]*c[5]*c[6]*c[11]^2-c[1]*c[5]*c[6]*c[8]*c[13]+2*c[2]*c[6]^2*c[8]*c[13]+z*c[1]*c[2]*c[5]*c[11]*c[13]-2*z*c[2]^2*c[6]*c[11]*c[13]-2*c[2]*c[6]^2*c[8]*c[14]-z*c[1]*c[2]*c[5]*c[10]*c[14]+2*z*c[2]^2*c[6]*c[10]*c[14]-2*c[1]^2*c[6]*c[11]*c[14]+2*z*c[2]^2*c[6]*c[11]*c[14]+2*z*c[1]^2*c[2]*c[14]^2-2*z^2*c[2]^3*c[14]^2+2*c[1]^2*c[6]*c[8]*c[15]-2*z*c[2]^2*c[6]*c[8]*c[15]-2*z*c[1]^2*c[2]*c[11]*c[15]+2*z^2*c[2]^3*c[11]*c[15], c[2]*c[5]*c[8]*c[10]^2-(1/2)*c[1]*c[2]*c[10]^3+(1/2)*z^3*c[1]*c[6]*c[8]^2*c[12]-c[2]*c[5]*c[8]^2*c[14]-(1/2)*z^3*c[1]*c[6]*c[8]^2*c[14]+(1/2)*c[1]*c[2]*c[8]^2*c[15], c[2]*c[6]^2*c[8]*c[10]*c[14]+(1/2)*z*c[1]*c[2]*c[5]*c[10]^2*c[14]-z*c[2]^2*c[6]*c[10]^2*c[14]-(1/2)*c[1]*c[5]*c[6]*c[8]*c[11]*c[14]+c[1]^2*c[6]*c[8]*c[14]^2-z*c[2]^2*c[6]*c[8]*c[14]^2-z*c[1]^2*c[2]*c[10]*c[14]^2+z^2*c[2]^3*c[10]*c[14]^2+(1/2)*c[1]*c[5]*c[6]*c[8]^2*c[15]-c[2]*c[6]^2*c[8]^2*c[15]-c[1]^2*c[6]*c[8]*c[10]*c[15]+z*c[2]^2*c[6]*c[8]*c[10]*c[15]-(1/2)*z*c[1]*c[2]*c[5]*c[8]*c[11]*c[15]+z*c[2]^2*c[6]*c[8]*c[11]*c[15]+z*c[1]^2*c[2]*c[8]*c[14]*c[15]-z^2*c[2]^3*c[8]*c[14]*c[15], c[1]^2*c[6]^2*c[11]^2-2*z*c[1]*c[2]*c[5]*c[6]*c[8]*c[13]-c[1]^2*c[6]^2*c[8]*c[13]+4*z*c[2]^2*c[6]^2*c[8]*c[13]+2*z^2*c[1]*c[2]^2*c[5]*c[11]*c[13]+z*c[1]^2*c[2]*c[6]*c[11]*c[13]-4*z^2*c[2]^3*c[6]*c[11]*c[13]+2*z*c[1]*c[2]*c[5]*c[6]*c[8]*c[14]-4*z*c[2]^2*c[6]^2*c[8]*c[14]-2*z^2*c[1]*c[2]^2*c[5]*c[10]*c[14]-z*c[1]^2*c[2]*c[6]*c[10]*c[14]+4*z^2*c[2]^3*c[6]*c[10]*c[14]-4*z*c[1]^2*c[2]*c[6]*c[11]*c[14]+4*z^2*c[2]^3*c[6]*c[11]*c[14]+4*z^2*c[1]^2*c[2]^2*c[14]^2-4*z^3*c[2]^4*c[14]^2+4*z*c[1]^2*c[2]*c[6]*c[8]*c[15]-4*z^2*c[2]^3*c[6]*c[8]*c[15]-4*z^2*c[1]^2*c[2]^2*c[11]*c[15]+4*z^3*c[2]^4*c[11]*c[15], c[2]*c[6]^2*c[8]*c[10]^2+(1/2)*z*c[1]*c[2]*c[5]*c[10]^3-z*c[2]^2*c[6]*c[10]^3+(1/2)*c[1]*c[5]*c[6]*c[8]^2*c[12]-c[2]*c[6]^2*c[8]^2*c[12]-c[1]^2*c[6]*c[8]*c[10]*c[12]+z*c[2]^2*c[6]*c[8]*c[10]*c[12]-(1/2)*c[1]*c[5]*c[6]*c[8]^2*c[14]+c[1]^2*c[6]*c[8]*c[10]*c[14]-z*c[2]^2*c[6]*c[8]*c[10]*c[14]-z*c[1]^2*c[2]*c[10]^2*c[14]+z^2*c[2]^3*c[10]^2*c[14]-(1/2)*z*c[1]*c[2]*c[5]*c[8]^2*c[15]+z*c[2]^2*c[6]*c[8]^2*c[15]+z*c[1]^2*c[2]*c[8]*c[10]*c[15]-z^2*c[2]^3*c[8]*c[10]*c[15] ];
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
fL := tt^6 + 1/95*(-576*z^3 - 1045)*tt^5 + 1/475*(48896*z^3 - 45600)*tt^4 + 1/12825*(10935552*z^3 + 10890800)*tt^3 + 1/1425*(-13053952*z^3 + 6171200)*tt^2 + 1/4275*(-364548096*z^3 - 65268800)*tt + 1/12825*(-2232188928*z^3 - 877952000);
L := Degree(fL) eq 1 select F else ext< F | fL >;
Ft := L;
pt := [ L!s : s in [ [ 8, 0, 0, 0, 0, 0 ], [ 1/41154*(-181656000*z^3 - 71230715), 1/6859*(-8526000*z^3 - 178695), 1/164616*(4386000*z^3 + 18956015), 1/109744*(1764000*z^3 - 269325), 1/877952*(-648000*z^3 - 1688625), 5625/46208 ], [ 1/45125*(-778496500*z + 1979050176), 1/180500*(-63472825*z + 2274520992), 1/180500*(209847875*z - 44214816), 1/288800*(-6235515*z - 47711808), 1/57760*(-1144503*z + 435456), 189/152*z ], [ 3, 0, 0, 0, 0, 0 ], [ 1/27075*(-194624125*z + 494892504), 1/433200*(-63472825*z + 2274520992), 1/433200*(209847875*z - 44214816), 1/231040*(-2078505*z - 15903936), 1/46208*(-381501*z + 145152), 315/608*z ], [ 1/20577*(-42868750*z + 108993600), 1/6859*(-214434*z + 10231200), 1/27436*(3791203*z - 877200), 1/54872*(-161595*z - 1058400), 1/438976*(-1013175*z + 388800), 3375/23104*z ], [ -4, 0, 0, 0, 0, 0 ], [ -10/3, 0, 0, 0, 0, 0 ], [ 1/92481447504161118663544324*(-29336505606709536937500000*z^3 - 74587930776975222864000000*z^2 - 189639471454925246263296000*z - 894673415568313141363344705), 1/92481447504161118663544324*(-12737822954005005187500000*z^3 - 32385856362026882832000000*z^2 - 82340891068207336501248000*z - 92340530887023746351842005), 1/369925790016644474654177296*(-3299800179530785593750000*z^3 - 8389726802104251528000000*z^2 - 21330841864477736097792000*z + 37543381464430121317881905), 1/184962895008322237327088648*(438270746695863609375000*z^3 + 1114301360713113396000000*z^2 + 2833106092177187257344000*z + 2015488004039330211769815), 1/5918812640266311594466836736*(885256323844599562500000*z^3 + 2250760137829741872000000*z^2 + 5722547313802239479808000*z - 4471910891126049733193025), 1/5918812640266311594466836736*(-102754299485957062500000*z^3 - 261252334543288752000000*z^2 - 664232860773346480128000*z + 40414743398590576171875) ], [ -4, 0, 0, 0, 0, 0 ], [ 0, 5/6, 0, 0, 0, 0 ], [ 1/46240723752080559331772162*(-17601903364025722162500000*z^3 - 44752758466185133718400000*z^2 - 113783682872955147757977600*z - 536804049340987884818006823), 1/46240723752080559331772162*(-7642693772403003112500000*z^3 - 19431513817216129699200000*z^2 - 49404534640924401900748800*z - 55404318532214247811105203), 1/184962895008322237327088648*(-1979880107718471356250000*z^3 - 5033836081262550916800000*z^2 - 12798505118686641658675200*z + 22526028878658072790729143), 1/92481447504161118663544324*(262962448017518165625000*z^3 + 668580816427868037600000*z^2 + 1699863655306312354406400*z + 1209292802423598127061889), 1/2959406320133155797233418368*(531153794306759737500000*z^3 + 1350456082697845123200000*z^2 + 3433528388281343687884800*z - 2683146534675629839915815), 1/2959406320133155797233418368*(-61652579691574237500000*z^3 - 156751400725973251200000*z^2 - 398539716464007888076800*z + 24248846039154345703125) ], [ -5, 0, 0, 0, 0, 0 ], [ 0, 1, 0, 0, 0, 0 ], [ -6, 0, 0, 0, 0, 0 ], [ 0, 0, 0, 0, 0, 0 ], [ 0, 0, 0, 0, 0, 0 ] ] ];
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
KMSEED := 1; KMDEG := 11;
// ---- stage KM: KOSZUL certificate via the Koszul complex at one point (appended to the stage-C part of a stage-K or
// stageRC _KS job, like stageHp_tail.m; make_stageKM.sh J SEED).  For NOT_PBW candidates (A^! Frobenius with
// H = (1+t)^D at the generic point, from stage K).
// Claim: if at ONE point p of the family (every level of Ft specialised at random integers) dim W_i(p) = dim W_i(generic)
// and the Koszul complex K(A_p) = A_p (x) W_i is exact, then the generic A is Koszul (induction on the internal degree:
// ranks of the Koszul differentials are lower semicontinuous, the terms are bundles near p, A_n = coker d_2), hence
// AS-regular (Smith: Koszul + A^! Frobenius; gldim D, polynomial growth).
// Exactness at p, in ALL degrees: a monomial order (letters permuted by pi, deglex) with a finite complete GB of A_p,
// and finite complete GBs of the left submodules im d_i of A_p (x) W_{i-1} (i = 2..D), encoded as two-sided ideals of
// k<x, e_1..e_m> + (e_s x_k, e_s e_t); complete because every GB element has degree <= md and the GB was computed to
// degree KMDEG >= 2 md - 1 (all overlaps).  The leading words (KMTIP lines) determine all Hilbert series; the exactness
// identities are checked by koszul_exact.py (automaton counts, recurrence bound) -> KOSZUL_COMPLEX_EXACT.
if not assigned KMSEED then KMSEED := 1; end if;
if not assigned KMDEG then KMDEG := 11; end if;
if not assigned HPRANGE then HPRANGE := 50; end if;
tS := Realtime();
SetSeed(KMSEED);
function SpecVals(L)
    vs := [* *];
    while Type(L) eq FldFunRat do
        Append(~vs, [ BaseRing(L)!Random([1..HPRANGE]) : j in [1..Rank(L)] ]);
        L := BaseRing(L);
    end while;
    return vs, L;
end function;
vals, KK := SpecVals(Ft);
function Spec(x)
    lev := 1;
    while Type(Parent(x)) eq FldFunRat do
        d := Evaluate(Denominator(x), vals[lev]);
        error if d eq 0, "KM: specialisation hits a denominator (change KMSEED)";
        x := Evaluate(Numerator(x), vals[lev]) / d;
        lev +:= 1;
    end while;
    return KK!x;
end function;
Es :=Matrix(KK, [ [ Spec(Eg[i, j]) : j in [1..D^2] ] : i in [1..NRel] ]);
if Rank(Es) lt NRel then printf "KMVERDICT %o RANK_DROP seed=%o\n", label, KMSEED; quit; end if;
// KMM (optional D x D integer matrix): change of basis x = KMM y before everything else (Koszulity is basis-free)
if assigned KMM then Es := EchelonForm(Es * KroneckerProduct(Matrix(KK, KMM), Matrix(KK, KMM))); end if;
// KMOP: work with A^op (Koszul iff A is): reverse every word
if assigned KMOP and KMOP then Es := Matrix(KK, NRel, D^2, [ [ Es[r, ((j-1) mod D)*D + (j-1) div D + 1] : j in [1..D^2] ] : r in [1..NRel] ]); end if;
W := [* IdentityMatrix(KK, D), EchelonForm(Es) *];
for i in [3..D] do
    Wp := W[i-1];
    L := KroneckerProduct(Wp, IdentityMatrix(KK, D));
    Rr := KroneckerProduct(IdentityMatrix(KK, D), Wp);
    Append(~W, EchelonForm(BasisMatrix(RowSpace(L) meet RowSpace(Rr))));
end for;
printf "KMDUAL %o %o seed=%o\n", label, [ Nrows(W[i]) : i in [1..D] ], KMSEED;
if [ Nrows(W[i]) : i in [1..D] ] ne [ Binomial(D, i) : i in [1..D] ] then
    printf "KMVERDICT %o DUAL_WRONG_AT_POINT seed=%o\n", label, KMSEED; quit;
end if;
// w in W_i = sum_k e_k (x) c_k(w), c_k(w) in W_{i-1} (coordinates in the basis W[i-1])
function Comp(i)
    res := [];
    for r in [1..Nrows(W[i])] do
        Append(~res, [ Solution(W[i-1], Vector(KK, [ W[i][r, (k-1)*D^(i-1) + j] : j in [1..D^(i-1)] ])) : k in [1..D] ]);
    end for;
    return res;
end function;
Cs := [* [] *] cat [* Comp(i) : i in [2..D] *];
// GBs for letter order pi (x_k -> letter k^pi; letter 1 largest, e's smallest); false if one is not complete
function KMGBs(pi)
    out := [* *];
    for i in [1..D] do
        m := (i eq 1) select 0 else Nrows(W[i-1]);
        FQ := FreeAlgebra(KK, D + m);
        X := [ FQ.(k^pi) : k in [1..D] ];
        E := [ FQ.(D + s) : s in [1..m] ];
        rels := [ &+[ FQ | Es[r,j] * X[(j-1) div D + 1] * X[(j-1) mod D + 1] : j in [1..D^2] | Es[r,j] ne 0 ] : r in [1..NRel] ];
        rels cat:= [ e * FQ.k : k in [1..D+m], e in E ];
        if i ge 2 then
            C := Cs[i];
            rels cat:= [ &+[ FQ | C[r][k][s] * X[k] * E[s] : k in [1..D], s in [1..m] | C[r][k][s] ne 0 ] : r in [1..#C] ];
        end if;
        GB := GroebnerBasis(rels, KMDEG);
        md := Max([ Degree(g) : g in GB ]);
        if 2*md - 1 gt KMDEG then return false, Sprintf("i=%o maxdeg=%o", i, md), out; end if;
        Append(~out, <i, m, [ ElementToSequence(LeadingMonomial(g)) : g in GB ]>);
    end for;
    return true, "", out;
end function;
found := false;
for pi in Sym(D) do
    ok, why, out := KMGBs(pi);
    printf "KMORDER %o %o complete=%o %o (%.1os)\n", label, [ k^pi : k in [1..D] ], ok, why, Realtime(tS);
    if ok then
        for t in out do for w in t[3] do printf "KMTIP %o %o\n", t[1], w; end for; end for;
        printf "KMVERDICT %o FINITE_GB order=%o op=%o seed=%o (%.1os)\n", label, [ k^pi : k in [1..D] ], assigned KMOP and KMOP, KMSEED, Realtime(tS);
        found := true; break;
    end if;
end for;
if not found then printf "KMVERDICT %o NO_FINITE_GB seed=%o (%.1os)\n", label, KMSEED, Realtime(tS); end if;
quit;
