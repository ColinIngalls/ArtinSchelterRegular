// AlgebraS23sigma: canonical unipotent twist, Nakayama diagonal, SPECIALISED at [ 52/11, 29/17, 5/53, 56/43, -28/41, -1, 94/3, -47/11, 43/8, -5/16 ]
B := Rationals();
F0 := B;
K := F0;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 + x1*x4 + 123775/9911*x3*x1 + 133439/120787*x3*x2 - 111/53*x3^2 - 111/53*x3*x4 - x4*x1 + 111/53*x4*x3,
  x1*x2 + 63/17*x3*x1 - 5/53*x3*x2 - x3^2 - x3*x4 + x4*x3,
  x1*x3 - x3*x1,
  x2*x1 + 63/17*x3*x1 - 5/53*x3*x2 - x3^2 - x3*x4 + x4*x3,
  x2^2 + x2*x4 - 82999/11849*x3*x1 - 65079/9911*x3*x2 + 29/17*x3^2 + 29/17*x3*x4 - x4*x2 - 29/17*x4*x3,
  x2*x3 - x3*x2
];
Eta := [ 1, 1, 1, 1 ];
Twisted := true;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

