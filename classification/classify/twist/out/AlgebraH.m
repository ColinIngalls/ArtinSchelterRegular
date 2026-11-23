// AlgebraH: canonical unipotent twist, Nakayama diagonal
B := Rationals();
F0 := B;
F1<h> := FunctionField(F0);
F2<f> := FunctionField(F1);
K := F2;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 - x2*x1 + (-1/2*f - 1/2)*x2^2,
  x1*x3 - 1/h*x4*x1 + (1/2/h*f + 1/2/h)*x4*x2,
  x1*x4 - 1/h*x3*x1 + (1/2/h*f + 1/2/h)*x3*x2,
  x2*x3 - 1/h*x4*x2,
  x2*x4 - 1/h*x3*x2,
  x3*x4 + x4*x3
];
Eta := [ 1/h^2, 1/h^2, -h^2, -h^2 ];
Twisted := true;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

