// AlgebraF4: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<q12> := FunctionField(F0);
F2<q14> := FunctionField(F1);
F3<t> := FunctionField(F2);
F4<s> := FunctionField(F3);
K := F4;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 - 1/q12*x2*x1,
  x1*x3 - 1/q14*x3*x1,
  x1*x4 + q12/q14^2*t*x3^2 - q12/q14^2*x4*x1,
  x2*x3 - 1/q14*x3*x2,
  x2*x4 + 1/q12/q14^2*s*x3^2 - 1/q12/q14^2*x4*x2,
  x3*x4 - 1/q14*x4*x3
];
Eta := [ 1/q14^3, 1/q14^3, q14, q14^5 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

