// AlgebraF3: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<q13> := FunctionField(F0);
F2<q23> := FunctionField(F1);
F3<t> := FunctionField(F2);
F4<s> := FunctionField(F3);
F5<q34> := FunctionField(F4);
K := F5;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 - q13*x2*x1,
  x1*x3 - 1/q34*x3*x1,
  x1*x4 - s*x2^2 - t*x3^2 - q23*x4*x1,
  x2*x3 - x3*x2,
  x2*x4 - q13*x4*x2,
  x3*x4 - 1/q34*x4*x3
];
Eta := [ q13*q23/q34, 1, 1, 1/q13/q23*q34 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

