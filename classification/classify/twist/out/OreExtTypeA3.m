// OreExtTypeA3: not twisted, Nakayama diagonal
B<p> := NumberField(Polynomial([RationalField() | 1, 1, 1]));
F0 := B;
F1<a> := FunctionField(F0);
F2<b> := FunctionField(F1);
F3<c> := FunctionField(F2);
F4<d> := FunctionField(F3);
K := F4;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 + (c + (b + (-p - 1)*a))/(c + (p*b + p*a))*x2*x3 + (c + ((-p - 1)*b + a))/(c + (p*b + p*a))*x3*x2,
  x1*x2 + (c + ((-p - 1)*b + a))/(c + (b + (-p - 1)*a))*x2*x1 + (c + (p*b + p*a))/(c + (b + (-p - 1)*a))*x3^2,
  x1*x3 + (c + (p*b + p*a))/(c + ((-p - 1)*b + a))*x2^2 + (c + (b + (-p - 1)*a))/(c + ((-p - 1)*b + a))*x3*x1,
  x1*x4 - 1/d*x4*x1,
  x2*x4 + (p + 1)/d*x4*x2,
  x3*x4 - p/d*x4*x3
];
Eta := [ 1/d, (-p - 1)/d, p/d, d^3 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

