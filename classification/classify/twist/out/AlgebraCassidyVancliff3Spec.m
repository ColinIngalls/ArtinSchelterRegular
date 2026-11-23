// AlgebraCassidyVancliff3Spec: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
K := F0;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 + x2*x4 + x4*x2,
  x1*x3 - x3*x1,
  x1*x4 - x4*x1,
  x2^2 - x4^2,
  x2*x3 + x3*x2 + x4^2,
  x3*x4 + x4*x3
];
Eta := [ -1, -1, -1, -1 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

