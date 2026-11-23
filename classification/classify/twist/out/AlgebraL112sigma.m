// AlgebraL112sigma: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<p0> := FunctionField(F0);
F2<p1> := FunctionField(F1);
F3<lambda> := FunctionField(F2);
F4<alpha> := FunctionField(F3);
F5<beta> := FunctionField(F4);
K := F5;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 - 1/p0*alpha/beta*x2*x1,
  x1*x3 - p1*alpha/beta*x3*x1,
  x1*x4 + (p0*p1 - p0^3 - p0^2 + p0)/p1*alpha/beta*x2^2 + (p0*p1 - p0^2)/p1*lambda*alpha/beta*x3*x2 + (p0*p1^2 + p0*p1 - p0^2 - p0)/p1*alpha/beta*x3^2 - p0/p1*alpha^2/beta^2*x4*x1,
  x2*x3 - x3*x2,
  x2*x4 - 1/p0*alpha/beta*x4*x2,
  x3*x4 - p1*alpha/beta*x4*x3
];
Eta := [ alpha^4/beta^4, 1, 1, 1/alpha^4*beta^4 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

