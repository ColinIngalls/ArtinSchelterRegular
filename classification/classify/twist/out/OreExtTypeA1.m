// OreExtTypeA1: not twisted, Nakayama diagonal
B<p> := NumberField(Polynomial([RationalField() | 1, 1, 1]));
F0 := B;
F1<a> := FunctionField(F0);
F2<b> := FunctionField(F1);
F3<c> := FunctionField(F2);
F4<d> := FunctionField(F3);
K := F4;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 + a/c*x2*x3 + b/c*x3*x2,
  x1*x2 + 1/a*b*x2*x1 + 1/a*c*x3^2,
  x1*x3 + 1/b*c*x2^2 + a/b*x3*x1,
  x1*x4 - 1/d*x4*x1,
  x2*x4 + (p + 1)/d*x4*x2,
  x3*x4 - p/d*x4*x3
];
Eta := [ 1/d, (-p - 1)/d, p/d, d^3 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

