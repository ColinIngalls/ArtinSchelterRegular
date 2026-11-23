// AlgebraVancliff: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<alpha> := FunctionField(F0);
F2<beta> := FunctionField(F1);
F3<lambda> := FunctionField(F2);
K := F3;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 - 1/alpha*x2*x1,
  x1*x3 - 1/lambda*x3*x1,
  x1*x4 - 1/alpha/lambda*x4*x1,
  x2*x3 - 1/beta*x3*x2 + (-1/alpha/beta*lambda + 1)/lambda*x4*x1,
  x2*x4 - 1/lambda*x4*x2,
  x3*x4 - 1/alpha*x4*x3
];
Eta := [ 1/alpha^2/lambda^2, alpha/beta/lambda, 1/alpha*beta*lambda, alpha^2*lambda^2 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

KnownName := "AlgebraVancliff";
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
