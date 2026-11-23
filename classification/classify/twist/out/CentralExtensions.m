// CentralExtensions: not twisted, Nakayama diagonal, SPECIALISED at [ 51/26, 19/10, 1/7, -43/13, -60/37, 58/21, 86/49, -53/50, 60/37, -77/50, 41/25, -26/21 ]
B := Rationals();
F0 := B;
K := F0;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x1^2 + 357/26*x2*x3 + 133/10*x3*x2 + 86/7*x4*x1 - 371/50*x4*x2 + 420/37*x4*x3 - 301/13*x4^2,
  x1*x2 + 247/255*x2*x1 + 26/357*x3^2 + 520/629*x4*x1 + 1066/1275*x4*x2 - 676/1071*x4*x3 + 1508/1071*x4^2,
  x1*x3 + 10/133*x2^2 + 255/247*x3*x1 - 53/95*x4*x1 - 77/95*x4*x2 + 82/95*x4*x3 - 600/703*x4^2,
  x1*x4 - x4*x1,
  x2*x4 - x4*x2,
  x3*x4 - x4*x3
];
Eta := [ 1, 1, 1, 1 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

