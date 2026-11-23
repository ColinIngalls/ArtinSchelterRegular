// AlgebraV: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<alpha> := FunctionField(F0);
PX<X> := PolynomialRing(F1);
F2<r1> := ext< F1 | X^2 + alpha^4 >;
K := F2;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 - x2^2,
  x1*x3 - 1/alpha*r1*x3*x1 + (-1/alpha*r1 + alpha)*x4*x2,
  x1*x4 - alpha*x4*x1,
  x2*x3 + 1/alpha*r1*x3*x2 + (1/alpha*r1 + alpha)*x4*x1,
  x2*x4 - alpha*x4*x2,
  x3*x4 - x4*x3
];
Eta := [ -r1, r1, -1/alpha^2, 1/alpha^2 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

