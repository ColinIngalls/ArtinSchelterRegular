// AlgebraCassidyVancliff1: not twisted, Nakayama diagonal
B<ii> := NumberField(Polynomial([RationalField() | 1, 0, 1]));
F0 := B;
F1<h> := FunctionField(F0);
K := F1;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 - x3^2,
  x1*x3 - x3*x1 - x4^2,
  x1*x4 + ii*x4*x1,
  x2^2 - x4^2,
  x2*x3 - ii*x3*x2,
  x2*x4 + x3^2 - x4*x2
];
Eta := [ 1, 1, 1, 1 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

