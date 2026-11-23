// AlgebraColinBrent: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<q> := FunctionField(F0);
F2<b> := FunctionField(F1);
F3<c0> := FunctionField(F2);
F4<c1> := FunctionField(F3);
F5<c2> := FunctionField(F4);
K := F5;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 + q/b*x2*x4 + 1/b*c1*x3^2 + 1/b*x4*x2,
  x1*x2 + 1/q*x2*x1 + 1/q*c0*x3^2 + 1/q*b*x4^2,
  x1*x3 + x3*x1,
  x1*x4 + b*x2^2 + c2*x3^2 + q*x4*x1,
  x2*x3 + x3*x2,
  x3*x4 + x4*x3
];
Eta := [ -1, -1, -1, -1 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

