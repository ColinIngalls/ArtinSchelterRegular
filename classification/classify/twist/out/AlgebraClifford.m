// AlgebraClifford: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<alpha> := FunctionField(F0);
K := F1;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 + 1/8*x2*x4 + 5/4*x3^2 + 1/8*x3*x4 + 1/8*x4*x2 + 1/8*x4*x3 + x4^2,
  x1*x2 + x2*x1 - 23/8*x2*x4 - 51/4*x3^2 + 1/8*x3*x4 - 23/8*x4*x2 + 1/8*x4*x3 - 3*x4^2,
  x1*x3 + 63/8*x2*x4 + x3*x1 + 183/4*x3^2 - 17/8*x3*x4 + 63/8*x4*x2 - 17/8*x4*x3 + 21*x4^2,
  x1*x4 - 29/4*x2*x4 - 95/2*x3^2 - 1/4*x3*x4 + x4*x1 - 29/4*x4*x2 - 1/4*x4*x3 - 25*x4^2,
  x2^2 + 7/8*x2*x4 + 19/4*x3^2 - 1/8*x3*x4 + 7/8*x4*x2 - 1/8*x4*x3 + 2*x4^2,
  x2*x3 - 41/8*x2*x4 + x3*x2 - 77/4*x3^2 + 7/8*x3*x4 - 41/8*x4*x2 + 7/8*x4*x3 - 9*x4^2
];
Eta := [ -1, -1, -1, -1 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

