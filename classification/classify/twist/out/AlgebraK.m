// AlgebraK: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<h> := FunctionField(F0);
F2<f> := FunctionField(F1);
F3<q> := FunctionField(F2);
PX<X> := PolynomialRing(F3);
F4<r1> := ext< F3 | X^2 - h^4*f >;
K := F4;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 - x2^2,
  x1*x3 - 1/h*r1*x3*x1,
  x1*x4 - h*x4*x1,
  x2*x3 + 1/h*r1*x3*x2,
  x2*x4 - h*x4*x2,
  x3*x4 - q*x4*x3
];
Eta := [ -r1, r1, 1/h^2/f*q, 1/h^2/q ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

