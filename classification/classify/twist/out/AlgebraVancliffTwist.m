// AlgebraVancliffTwist: not twisted, Nakayama diagonal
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
  x2*x3 + 1/beta*x3*x2 + (1/alpha/beta*lambda - 1)/lambda*x4*x1,
  x2*x4 + 1/lambda*x4*x2,
  x3*x4 + 1/alpha*x4*x3
];
Eta := [ 1/alpha^2/lambda^2, alpha/beta/lambda, 1/alpha*beta*lambda, alpha^2*lambda^2 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

