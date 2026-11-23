// AlgebraS: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<alpha> := FunctionField(F0);
K := F1;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 + x2*x1,
  x1*x3 + 1/4/alpha*x3*x1 - 1/4/alpha*x3*x2 - 1/4/alpha*x4*x1 - 1/4/alpha*x4*x2,
  x1*x4 - 1/4/alpha*x3*x1 - 1/4/alpha*x3*x2 + 1/4/alpha*x4*x1 - 1/4/alpha*x4*x2,
  x2*x3 - 1/4/alpha*x3*x1 + 1/4/alpha*x3*x2 - 1/4/alpha*x4*x1 - 1/4/alpha*x4*x2,
  x2*x4 - 1/4/alpha*x3*x1 - 1/4/alpha*x3*x2 - 1/4/alpha*x4*x1 + 1/4/alpha*x4*x2,
  x3*x4 + x4*x3
];
Eta := [ -1/4/alpha^2, -1/4/alpha^2, -4*alpha^2, -4*alpha^2 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

