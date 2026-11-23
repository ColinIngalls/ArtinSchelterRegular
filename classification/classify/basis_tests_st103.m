// basis_tests_st103.m (m2box, ~/scratch/classify): st103_2022_1 (rigid, maximal, uncertified) -- rerun the
// basis-dependent certificates (PBW of A^!, torus degenerations (Test D), Ore (Test O), skew Clifford) after
//  (1) the change of basis u = x1 + a x3, v = x1 - a x3 (a^2 = -1/2), s = x2 + i x4, t = x2 - i x4, which turns
//      x1^2 + 1/2 x3^2 into 1/2(uv + vu) and x2^2 + x4^2 into 1/2(st + ts);
//  (2) random linear changes of coordinates over GF(p), p = 1 mod 8 (zeta_8 in GF(p)).
D := 4; w2 := func< a, b | (a-1)*D + b >;
load "nakayama_lib.m"; load "qc_lib.m"; load "r_lib.m";
if not assigned NTRIES then NTRIES := 20; end if;
if Type(NTRIES) eq MonStgElt then NTRIES := StringToInteger(NTRIES); end if;
SetSeed(1);
K<z> := CyclotomicField(8);
F<x1,x2,x3,x4> := FreeAlgebra(K, 4);
rels := [ x1^2 + 1/2*x3^2 + 1/2*(z^3 - z)*x4*x2, x1*x3 - z*x3*x1 - x4^2, x1*x4 + 1/2*(z^2 - 1)*x3*x2,
          x2^2 + (-z^3 + z)*x3*x1 + x4^2, x2*x3 + (-z^2 - 1)*x4*x1, x2*x4 + x3^2 + z^3*x4*x2 ];
Rm := Matrix(K, 6, 16, [ [ &+[ K | Coefficients(r)[k] : k in [1..#Monomials(r)] | ElementToSequence(Monomials(r)[k]) eq [a,b] ] : a in [1..4], b in [1..4] ] : r in rels ]);
Transform := func< R, Q | Matrix(BaseRing(R), Nrows(R), D^2, [ Eltseq(Transpose(Q) * Matrix(BaseRing(R), D, D, [ R[r, j] : j in [1..D^2] ]) * Q) : r in [1..Nrows(R)] ]) >;

procedure AllTests(label, R, L)
    t0 := Realtime();
    H, frob := DualHF(R, D);
    okP, whyP := PBWSearch(R, D);
    okD, whyD := DegenSearch(R, D, L);
    swap := [ ((j-1) mod D) * D + (j-1) div D + 1 : j in [1..D^2] ];
    Rop := Matrix(BaseRing(R), Nrows(R), D^2, [ [ R[r, swap[j]] : j in [1..D^2] ] : r in [1..Nrows(R)] ]);
    whyO := [];
    okO := false;
    for op in [false, true] do for i in [1..D] do
        ok, why := OreTest(op select Rop else R, D, i, L);
        Append(~whyO, Sprintf("x%o%o:%o", i, op select "op" else "", why));
        if ok then okO := true; end if;
    end for; end for;
    qv, qinfo := QCTest(R);
    printf "%o dualH=%o frob=%o | PBW %o %o | DEGEN %o %o | ORE %o %o | QC %o %o (%.1os)\n", label, H, frob,
        okP, whyP, okD, whyD, okO, okO select [ w : w in whyO | Position(w, "ore[") gt 0 ] else whyO, qv, qinfo, Realtime(t0);
end procedure;

// (0) original coordinates, (1) the "uv + vu" basis
AllTests("ORIGINAL", Rm, 3);
sq2 := z - z^3; a := z^2 / sq2;                   // a^2 = -1/2
assert a^2 eq -1/2;
P := Matrix(K, 4, 4, [ 1,0,a,0,  0,1,0,z^2,  1,0,-a,0,  0,1,0,-z^2 ]);   // y = P x: y1 = u, y2 = s, y3 = v, y4 = t
Q := P^-1;
R1 := Transform(Rm, Q);
FY<u,s,v,t> := FreeAlgebra(K, 4); ys := [u,s,v,t];
printf "NEW RELATIONS (y1,y2,y3,y4) = (u,s,v,t), u,v = x1 +- a x3, s,t = x2 +- i x4:\n";
for r in [1..6] do printf "  %o\n", &+[ FY | R1[r, w2(p, q)] * ys[p] * ys[q] : p, q in [1..4] | R1[r, w2(p, q)] ne 0 ]; end for;
ok1, S1 := Nakayama(R1); printf "Nakayama in new basis diagonal: %o\n", IsDiagonal(S1);
AllTests("UV_BASIS", R1, 3);

// (2) random coordinates mod p
p := 30000; repeat p := NextPrime(p); until p mod 8 eq 1;
Fp := GF(p);
w := [ x : x in Fp | x ne 0 and x^4 eq -1 ][1];   // a primitive 8th root of unity
red := func< c | &+[ Fp | Fp!e[k] * w^(k-1) : k in [1..#e] ] where e is Eltseq(c) >;
Rp := Matrix(Fp, 6, 16, [ [ red(Rm[r, j]) : j in [1..16] ] : r in [1..6] ]);
printf "p = %o, zeta_8 -> %o\n", p, w;
AllTests("MODP_ORIGINAL", Rp, 2);
for tr in [1..NTRIES] do
    repeat g := Matrix(Fp, 4, 4, [ Random([-5..5]) : k in [1..16] ]); until Determinant(g) ne 0;
    AllTests(Sprintf("MODP_RANDOM %o g=%o", tr, Eltseq(ChangeRing(g, Integers()))), Transform(Rp, g), 2);
end for;
quit;
