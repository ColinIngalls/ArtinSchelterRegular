// CentExtTypeE: not twisted, Nakayama diagonal
B<zeta_9> := CyclotomicField(9);
F0 := B;
F1<d> := FunctionField(F0);
K := F1;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 - x2*x1,
  x1*x3 - x3*x1,
  x1*x4 - x4*x1,
  x2^2 + zeta_9*x3*x4 + (-zeta_9^5 - zeta_9^2)*x4*x3,
  x2*x3 + zeta_9*x3*x2 + zeta_9^5*x4^2,
  x2*x4 + (-zeta_9^4 - zeta_9)*x3^2 + zeta_9^5*x4*x2
];
Eta := [ 1, zeta_9, -zeta_9^4 - zeta_9, zeta_9^4 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

