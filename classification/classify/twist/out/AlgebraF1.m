// AlgebraF1: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<q14> := FunctionField(F0);
F2<q13> := FunctionField(F1);
F3<q23> := FunctionField(F2);
F4<q24> := FunctionField(F3);
F5<t> := FunctionField(F4);
K := F5;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 - q14^2/q13*x2*x1,
  x1*x3 - 1/q24*x3*x1,
  x1*x4 + 1/q23*t*x3^2 - 1/q23*x4*x1,
  x2*x3 - 1/q14*x3*x2,
  x2*x4 - 1/q13*x4*x2,
  x3*x4 - 1/q24*x4*x3
];
Eta := [ q14^2/q13/q23/q24, 1/q14^3, q14, q13*q23*q24 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

