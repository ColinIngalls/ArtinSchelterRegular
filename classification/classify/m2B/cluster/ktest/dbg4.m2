mk = (R) -> (
  zz := R_"zz"; v := i -> R_("v_"|toString i); y := i -> R_("y_"|toString i);
  B := matrix{{v 15, v 10, v 8, v 9, v 6, -zz^2*v 16},{v 12, v 7, v 4, v 5, v 3, -zz^2*v 13},{zz^7*v 16, zz^7*v 10, zz^7*v 7, zz^7*v 8, zz^7*v 4, -zz^6*v 14},{zz^7*v 13, zz^7*v 9, zz^7*v 5, zz^7*v 6, zz^7*v 3, -zz^6*v 11}};
  Z := ideal(zz^8+1, v 1, v 2, v 11, v 12, v 14, v 15);
  K := matrix{{1_R},{y 1},{y 2},{y 3}};
  trim(Z + ideal flatten entries (transpose(K)*B)));
R1 = QQ[y_1..y_3, v_1..v_16, zz, MonomialOrder=>{Eliminate 3}];
J = mk R1;
t = cpuTime(); G = gens gb J; stderr << "elim-order, zz last " << cpuTime()-t << " " << numcols G << endl;
R2 = QQ[y_1..y_3, v_1..v_16, zz, MonomialOrder=>{3, 16, 1}];
J = mk R2;
t = cpuTime(); G = gens gb J; stderr << "block order, zz own block " << cpuTime()-t << " " << numcols G << endl;
R3 = QQ[v_1..v_16, y_1..y_3, zz];
J = mk R3;
t = cpuTime(); P = minimalPrimes J; stderr << "mp zz last " << cpuTime()-t << " " << #P << endl;
