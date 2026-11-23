// OreExtTypeS2: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<a> := FunctionField(F0);
F2<d> := FunctionField(F1);
F3<alpha> := FunctionField(F2);
K := F3;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 - 1/d*x2*x1,
  x1*x3 + 1/alpha*x3*x1,
  x1*x4 - 1/alpha*x4*x1,
  x2*x3 - a*d*x3*x2,
  x2*x4 + a*d*x4*x2,
  x3^2 - x4^2
];
Eta := [ 1/d/alpha^2, a^2*d^3, 1/a/d*alpha, 1/a/d*alpha ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

