// AlgebraN: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<h> := FunctionField(F0);
F2<f> := FunctionField(F1);
F3<g> := FunctionField(F2);
K := F3;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 + x2*x1,
  x1*x3 + 1/h*g/(g^2 - f^2)*x3*x2 + 1/h*f/(g^2 - f^2)*x4*x2,
  x1*x4 + 1/h*f/(g^2 - f^2)*x3*x2 + 1/h*g/(g^2 - f^2)*x4*x2,
  x2*x3 - 1/h*g/(g^2 - f^2)*x3*x1 + 1/h*f/(g^2 - f^2)*x4*x1,
  x2*x4 + 1/h*f/(g^2 - f^2)*x3*x1 - 1/h*g/(g^2 - f^2)*x4*x1,
  x3*x4 + x4*x3
];
Eta := [ 1/h^2/(g^2 - f^2), 1/h^2/(g^2 - f^2), h^2*g^2 - h^2*f^2, h^2*g^2 - h^2*f^2 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

