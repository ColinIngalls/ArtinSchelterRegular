// AlgebraCassidyVancliff2: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<alpha1> := FunctionField(F0);
F2<alpha2> := FunctionField(F1);
F3<beta1> := FunctionField(F2);
F4<beta2> := FunctionField(F3);
K := F4;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 - alpha1*x3^2 - beta1*x4^2,
  x1*x3 + x3*x1 - beta2*x4^2,
  x1*x4 - alpha2*x3^2 + x4*x1,
  x2^2 - x4^2,
  x2*x3 - x3*x2,
  x2*x4 - x3^2 + x4*x2
];
Eta := [ -1, -1, -1, -1 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

