// CentExtTypeS1dash: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<a> := FunctionField(F0);
F2<alpha> := FunctionField(F1);
K := F2;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 + a/alpha*x2*x1,
  x1*x3 - x3*x1,
  x1*x4 + 1/a*x2^2 + 1/a*x4*x1,
  x2*x3 - x3*x2,
  x2*x4 + a/alpha*x4*x2,
  x3*x4 - x4*x3
];
Eta := [ 1/alpha, 1, 1, alpha ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

