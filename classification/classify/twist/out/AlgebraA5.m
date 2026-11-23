// AlgebraA5: not twisted, Nakayama diagonal
B<i> := NumberField(Polynomial([RationalField() | 1, 0, 1]));
F0 := B;
F1<a1> := FunctionField(F0);
F2<a4> := FunctionField(F1);
F3<a7> := FunctionField(F2);
F4<d> := FunctionField(F3);
K := F4;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 + 1/a1*a4*d^2*x2^2,
  x1*x2 + x2*x1 - 1/a4*a7*x3^2,
  x1*x4 + 1/d*x4*x1,
  x2*x3 + x3*x2,
  x2*x4 - 1/d*x4*x2,
  x3*x4 - i/d*x4*x3
];
Eta := [ -1/d, 1/d, i/d, -d^3 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

