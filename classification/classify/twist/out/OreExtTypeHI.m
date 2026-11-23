// OreExtTypeHI: not twisted, Nakayama diagonal
B<zeta_4> := CyclotomicField(4);
F0 := B;
F1<d> := FunctionField(F0);
K := F1;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 + zeta_4*x2*x3 - zeta_4*x3*x2,
  x1*x3 - zeta_4*x3*x1,
  x1*x4 + zeta_4/d*x4*x1,
  x2^2 - x3^2,
  x2*x4 - 1/d*x4*x2,
  x3*x4 + 1/d*x4*x3
];
Eta := [ -1/d, 1/d, 1/d, d^3 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

