// AlgebraL: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<h> := FunctionField(F0);
F2<f> := FunctionField(F1);
F3<q> := FunctionField(F2);
K := F3;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 - 1/h/f*x3*x1,
  x1*x3 - 1/h/f*x2*x1,
  x1*x4 - 1/q*x4*x1,
  x2*x3 + x3*x2,
  x2*x4 - h*x4*x3,
  x3*x4 - h*x4*x2
];
Eta := [ 1/h^2/f^2/q, -h^2*f, -h^2*f, 1/h^2*q ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

