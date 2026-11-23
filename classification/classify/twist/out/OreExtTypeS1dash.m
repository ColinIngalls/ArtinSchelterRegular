// OreExtTypeS1dash: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<a> := FunctionField(F0);
F2<b> := FunctionField(F1);
F3<c> := FunctionField(F2);
F4<d> := FunctionField(F3);
F5<alpha> := FunctionField(F4);
K := F5;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 + a/alpha*x2*x1,
  x1*x3 - 1/c^2/d*x3*x1,
  x1*x4 + 1/a*x2^2 + 1/a*x4*x1,
  x2*x3 - 1/b/c/d*x3*x2,
  x2*x4 + a/alpha*x4*x2,
  x3*x4 - b^2*d*x4*x3
];
Eta := [ 1/c^2/d/alpha, 1/b/c/d, b^3*c^3*d^3, 1/b^2/d*alpha ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

