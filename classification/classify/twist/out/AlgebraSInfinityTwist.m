// AlgebraSInfinityTwist: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<alpha> := FunctionField(F0);
F2<beta> := FunctionField(F1);
K := F2;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 + (-beta - alpha)/(beta - 1)*x3^2 + (alpha + 1)*beta/(beta - 1)*x4^2,
  x1*x2 + (-1/2*alpha - 1/2)*x3*x4 + (1/2*alpha - 1/2)*x4*x3,
  x1*x3 + (beta - 1)/(beta + 1)*x3*x1 - 2*beta/(beta + 1)*x4*x2,
  x2*x1 + (1/2*alpha - 1/2)*x3*x4 + (-1/2*alpha - 1/2)*x4*x3,
  x2^2 + (-alpha - 1)/(beta - 1)*x3^2 + (alpha*beta + 1)/(beta - 1)*x4^2,
  x2*x4 - 2/(beta + 1)*x3*x1 + (-beta + 1)/(beta + 1)*x4*x2
];
Eta := [ -1, -1, -1, -1 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

