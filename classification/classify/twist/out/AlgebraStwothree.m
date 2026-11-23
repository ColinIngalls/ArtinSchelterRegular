// AlgebraStwothree: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<b1> := FunctionField(F0);
F2<b2> := FunctionField(F1);
F3<b3> := FunctionField(F2);
F4<d1> := FunctionField(F3);
F5<d2> := FunctionField(F4);
F6<d3> := FunctionField(F5);
K := F6;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1*x2 - x2*x1 - x2^2 - b1*x3*x2 + (b2 + 2)*x4*x2 - d1*x4*x3,
  x1*x3 - x3*x1 + (b3 + 2)*x3*x2 - x3^2 - d2*x4*x2 - b2*x4*x3,
  x1*x4 - d3*x3*x2 - x4*x1 - b3*x4*x2 + (b1 + 2)*x4*x3 - x4^2,
  x2*x3 - x3*x2,
  x2*x4 - x4*x2,
  x3*x4 - x4*x3
];
Eta := [ 1, 1, 1, 1 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

