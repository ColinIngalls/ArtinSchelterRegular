// AlgebraTetrahedron: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<q12> := FunctionField(F0);
F2<q13> := FunctionField(F1);
F3<q14> := FunctionField(F2);
F4<q23> := FunctionField(F3);
F5<q24> := FunctionField(F4);
F6<q34> := FunctionField(F5);
K := F6;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 - 1/q14*x2*x1,
  x1*x3 - 1/q24*x3*x1,
  x1*x4 - 1/q34*x4*x1,
  x2*x3 - q12*x3*x2,
  x2*x4 - q13*x4*x2,
  x3*x4 - q23*x4*x3
];
Eta := [ 1/q14/q24/q34, q12*q13*q14, 1/q12*q23*q24, 1/q13/q23*q34 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

