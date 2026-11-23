// AlgebraR3a: canonical unipotent twist, Nakayama diagonal
B := Rationals();
F0 := B;
F1<alpha> := FunctionField(F0);
K := F1;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 + 2/3*x1*x3 - 4/35*x2^2 - 4/105*x2*x3 - 2/5*x3*x1 + 4/105*x3*x2 - 2*x4*x1 - 4/15*x4*x2 - 64/15*x4*x3,
  x1*x2 + 2/3*x1*x3 - 2/7*x2^2 - 2/21*x2*x3 + 2/21*x3*x2 - 11/3*x4*x2 - 11/3*x4*x3,
  x1*x4 - x4*x1 + 5*x4^2,
  x2*x1 - 6/35*x2^2 - 2/35*x2*x3 + 2/5*x3*x1 + 2/35*x3*x2 + 1/2*x4*x1 - 2/5*x4*x2 + 3/5*x4*x3,
  x2*x4 + 5*x4*x1 - x4*x2 - 45/2*x4^2,
  x3*x4 - 45/2*x4*x1 + 5*x4*x2 - x4*x3 + 195/2*x4^2
];
Eta := [ 1, 1, 1, 1 ];
Twisted := true;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

