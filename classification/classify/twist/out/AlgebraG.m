// AlgebraG: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<p> := FunctionField(F0);
F2<h> := FunctionField(F1);
F3<f> := FunctionField(F2);
K := F3;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 - x2*x1,
  x1*x3 - 1/p^2/h*x3*x1 + 1/p^2/h*x3*x2 + 1/p^3/h*x4*x2,
  x1*x4 + 1/p/h*f*x3*x2 - 1/h*x4*x1 - 1/p/h*x4*x2,
  x2*x3 - 1/p/h*x3*x2,
  x2*x4 - 1/p/h*x4*x2,
  x3*x4 - 1/p*x4*x3
];
Eta := [ 1/p^2/h^2, 1/p^2/h^2, p^2*h^2, p^2*h^2 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

