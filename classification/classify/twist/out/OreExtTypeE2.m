// OreExtTypeE2: not twisted, Nakayama diagonal
B<zeta_9> := CyclotomicField(9);
F0 := B;
F1<a> := FunctionField(F0);
F2<d> := FunctionField(F1);
K := F2;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 + (-zeta_9^5 - zeta_9^2)*x2*x3 + zeta_9*x3*x2,
  x1*x2 + zeta_9^5*x2*x1 + (-zeta_9^4 - zeta_9)*x3^2,
  x1*x3 + zeta_9^5*x2^2 + zeta_9*x3*x1,
  x1*x4 - 1/d*x4*x1,
  x2*x4 + (zeta_9^3 + 1)/d*x4*x2,
  x3*x4 - zeta_9^3/d*x4*x3
];
Eta := [ zeta_9/d, zeta_9/d, zeta_9/d, (-zeta_9^3 - 1)*d^3 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

