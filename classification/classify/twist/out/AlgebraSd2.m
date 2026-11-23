// AlgebraSd2: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<alpha> := FunctionField(F0);
F2<beta> := FunctionField(F1);
F3<d1> := FunctionField(F2);
F4<d2> := FunctionField(F3);
K := F4;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 + ((alpha/(alpha + 1)*beta + 1/(alpha + 1))*d2 + (-1/(alpha + 1)*beta + 1/(alpha + 1))*d1)/(d2 + (-1/(alpha + 1)*beta + 1/(alpha + 1))*d1)*x2^2 + (1/(alpha + 1)*beta - 1/(alpha + 1))*d1/(d2 + (-1/(alpha + 1)*beta + 1/(alpha + 1))*d1)*x3^2 + ((-1/(alpha + 1)*beta + 1/(alpha + 1))*d2 + (-1/(alpha + 1)*beta + 1/(alpha + 1))*d1)/(d2 + (-1/(alpha + 1)*beta + 1/(alpha + 1))*d1)*x4^2,
  x1*x2 + x2*x1 - 1/alpha*x3*x4 + 1/alpha*x4*x3,
  x1*x3 + (beta - 1)/(beta + 1)*x3*x1 + 2*beta/(beta + 1)*x4*x2,
  x1*x4 + (2*alpha/(alpha + 1)*beta + 2/(alpha + 1))/(beta + 1)*x3*x2 + ((-alpha + 1)/(alpha + 1)*beta + (alpha - 1)/(alpha + 1))/(beta + 1)*x4*x1,
  x2*x3 + ((-alpha + 1)/(alpha + 1)*beta + (alpha - 1)/(alpha + 1))/(beta + 1)*x3*x2 + (-2/(alpha + 1)*beta - 2*alpha/(alpha + 1))/(beta + 1)*x4*x1,
  x2*x4 - 2/(beta + 1)*x3*x1 + (beta - 1)/(beta + 1)*x4*x2
];
Eta := [ -1, -1, 1, 1 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

