// AlgebraSklyanin: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<alpha> := FunctionField(F0);
F2<beta> := FunctionField(F1);
K := F2;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 + (-1/2*alpha - 1/2)*x3*x4 + (-1/2*alpha + 1/2)*x4*x3,
  x1*x3 + (beta - 1)/(beta + 1)*x3*x1 - 2*beta/(beta + 1)*x4*x2,
  x1*x4 + (2/(alpha + 1)*beta + 2*alpha/(alpha + 1))/(beta + 1)*x3*x2 + ((-alpha + 1)/(alpha + 1)*beta + (alpha - 1)/(alpha + 1))/(beta + 1)*x4*x1,
  x2*x1 + (1/2*alpha - 1/2)*x3*x4 + (1/2*alpha + 1/2)*x4*x3,
  x2*x3 + ((-alpha + 1)/(alpha + 1)*beta + (alpha - 1)/(alpha + 1))/(beta + 1)*x3*x2 + (-2*alpha/(alpha + 1)*beta - 2/(alpha + 1))/(beta + 1)*x4*x1,
  x2*x4 + 2/(beta + 1)*x3*x1 + (beta - 1)/(beta + 1)*x4*x2
];
Eta := [ 1, 1, 1, 1 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

KnownName := "AlgebraSklyanin";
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
