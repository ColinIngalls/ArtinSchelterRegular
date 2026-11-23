// CainesAlgebra: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<a> := FunctionField(F0);
F2<b> := FunctionField(F1);
F3<c> := FunctionField(F2);
F4<d> := FunctionField(F3);
K := F4;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 + 1/a*x3*x4 - 1/a*x4*x3,
  x1*x3 - x3*x1 + b/c*d*x4*x1 - d*x4*x2,
  x1*x4 - c*x3^2 + x4*x1,
  x2*x1 - 1/a*x3*x4 + 1/a*x4*x3,
  x2*x3 - x3*x2 - b^2/c^2*d*x4*x1 + b/c*d*x4*x2,
  x2*x4 - b*x3^2 + x4*x2
];
Eta := [ 1, 1, 1, 1 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

