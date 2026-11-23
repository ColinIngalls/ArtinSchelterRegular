// OreExtTypeB1: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<a> := FunctionField(F0);
F2<d> := FunctionField(F1);
F3<alpha> := FunctionField(F2);
K := F3;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 - x2^2 + (-a + 1)*x3^2,
  x1*x2 + x2*x1 + x2^2 - x3^2,
  x1*x3 + a*x2*x3 - x3*x1 - a*x3*x2,
  x1*x4 - 1/d*x4*x1,
  x2*x4 - 1/d*x4*x2,
  x3*x4 + 1/d*x4*x3
];
Eta := [ 1/d, 1/d, 1/d, d^3 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

