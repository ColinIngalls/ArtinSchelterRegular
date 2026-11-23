// AlgebraL112: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<p0> := FunctionField(F0);
F2<p1> := FunctionField(F1);
F3<lambda> := FunctionField(F2);
K := F3;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 + (p1 - p0)/(p1 - p0^2 - p0 + 1)*lambda*x2*x1 + (p1^2 + p1 - p0 - 1)/(p1 - p0^2 - p0 + 1)*x2^2 + 1/p0*p1/(p1 - p0^2 - p0 + 1)*x3*x4 - 1/(p1 - p0^2 - p0 + 1)*x4*x3,
  x1*x2 - x2*x1,
  x1*x3 - p0*x3*x1,
  x1*x4 - 1/p0*x4*x1,
  x2*x3 - 1/p1*x3*x2,
  x2*x4 - p1*x4*x2
];
Eta := [ 1, 1, 1, 1 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

