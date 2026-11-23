// CentExtTypeS1: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<a> := FunctionField(F0);
F2<alpha> := FunctionField(F1);
F3<beta> := FunctionField(F2);
K := F3;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 - x2*x1,
  x1*x3 + a/alpha*x3*x1,
  x1*x4 + 1/a/beta*x4*x1,
  x2*x3 - x3*x2,
  x2*x4 - x4*x2,
  x3*x4 + a*x4*x3
];
Eta := [ 1/alpha/beta, 1, alpha, beta ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

