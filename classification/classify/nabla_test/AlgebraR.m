// AlgebraR: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<alpha> := FunctionField(F0);
PX<X> := PolynomialRing(F1);
F2<r1> := ext< F1 | X^2 + 1/alpha^4 >;
K := F2;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 - x2^2,
  x1*x3 + alpha*x4*x2,
  x1*x4 + alpha^3*r1*x3*x2 + (alpha^3*r1 - alpha)*x4*x1,
  x2*x3 + (-alpha^3*r1 - alpha)*x3*x2 - alpha^3*r1*x4*x1,
  x2*x4 + alpha*x3*x1,
  x3^2 - x4^2
];
Eta := [ alpha^4*r1, -alpha^4*r1, r1, -r1 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

KnownName := "AlgebraR";
// cross-check: HH*(nabla A) of a known algebra (loaded before: K, Rels)
load "nabla_lib.m";
Dn := 4;
Rm := ZeroMatrix(K, #Rels, Dn^2);
for i in [1..#Rels] do
    cs := Coefficients(Rels[i]); ms := Monomials(Rels[i]);
    for j in [1..#cs] do w := ElementToSequence(ms[j]); Rm[i, (w[1]-1)*Dn + w[2]] +:= cs[j]; end for;
end for;
t0 := Realtime();
h, hA, img, _, _ := NablaHH(Rm, []);
printf "NABLA %o HH(nabla A) = %o  HH2(A)_0 = %o  image of HH2(A)_0 = %o (%.1os)\n", KnownName, h, hA, img, Realtime(t0);
quit;
