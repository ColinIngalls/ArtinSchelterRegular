// CentExtTypeB: not twisted, Nakayama diagonal
B := Rationals();
F0 := B;
F1<a> := FunctionField(F0);
F2<l11> := FunctionField(F1);
F3<l12> := FunctionField(F2);
F4<l22> := FunctionField(F3);
K := F4;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 - x2*x3 - x3*x2 - x3^2 - l11*x4*x2 - l12*x4*x3,
  x1*x2 + a*x1*x3 - x2*x1 - a*x3*x1,
  x1*x4 - x4*x1,
  x2^2 + (-a + 1)*x2*x3 + (-a + 1)*x3*x2 - a*x3^2 + (l12 - a*l11)*x4*x2 + (l22 - a*l12)*x4*x3,
  x2*x4 - x4*x2,
  x3*x4 - x4*x3
];
Eta := [ -1, 1, 1, 1 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

