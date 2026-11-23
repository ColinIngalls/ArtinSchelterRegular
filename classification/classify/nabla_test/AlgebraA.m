// AlgebraA: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<alpha> := FunctionField(F0);
K := F1;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 - x2*x1,
  x1*x3 - 1/alpha*x3*x1 + 1/alpha*x4*x2,
  x1*x4 - 2/alpha*x3*x1 - 1/alpha*x4*x1 + 1/alpha*x4*x2,
  x2*x3 - 1/alpha*x3*x2,
  x2*x4 - 1/alpha*x4*x2,
  x3^2 + x3*x4 - x4*x3
];
Eta := [ 1/alpha^2, 1/alpha^2, alpha^2, alpha^2 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

KnownName := "AlgebraA";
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
