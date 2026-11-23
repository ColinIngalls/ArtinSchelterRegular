// AlgebraC: not twisted, Nakayama diagonal
B<ii> := NumberField(Polynomial([RationalField() | 1, 1, 1]));
F0 := B;
F1<h> := FunctionField(F0);
K := F1;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 - ii*x2*x1,
  x1*x3 - 1/3/h*x3*x1 + 1/3/h*x3*x2 + 1/3/h*x4*x1 + 1/3*(ii + 1)/h*x4*x2,
  x1*x4 - 1/3/h*x3*x1 + 1/3*(-ii - 1)/h*x3*x2 + 1/3/h*x4*x1 - 1/3*ii/h*x4*x2,
  x2*x3 - 1/3/h*x3*x1 + 1/3/h*x3*x2 + 1/3*(-ii - 1)/h*x4*x1 - 1/3*ii/h*x4*x2,
  x2*x4 + 1/3*(-2*ii - 2)/h*x3*x1 + 1/3*ii/h*x3*x2 + 1/3*ii/h*x4*x1 + 1/3*(ii + 1)/h*x4*x2,
  x3*x4 + (ii + 1)*x4*x3
];
Eta := [ -1/3*ii/h^2, -1/3*ii/h^2, (3*ii + 3)*h^2, (3*ii + 3)*h^2 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

