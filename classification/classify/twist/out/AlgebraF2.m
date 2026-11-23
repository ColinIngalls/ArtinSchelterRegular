// AlgebraF2: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<q12> := FunctionField(F0);
F2<t> := FunctionField(F1);
F3<q13> := FunctionField(F2);
F4<q14> := FunctionField(F3);
F5<q23> := FunctionField(F4);
K := F5;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 - q14*x2*x1,
  x1*x3 - 1/q13/q14/q23*x3*x1,
  x1*x4 - 1/q13/q23*x4*x1,
  x2*x3 - 1/q12*x3*x2 + 1/q12*t*x4*x1,
  x2*x4 - 1/q13*x4*x2,
  x3*x4 - 1/q23*x4*x3
];
Eta := [ 1/q13^2/q23^2, 1/q12/q13/q14, q12*q13*q14, q13^2*q23^2 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

