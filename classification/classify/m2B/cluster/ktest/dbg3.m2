for kk in {ZZ/17} do (
R = kk[zz, v_1..v_16, y_1..y_3];
B = matrix{{v_15, v_10, v_8, v_9, v_6, -zz^2*v_16},{v_12, v_7, v_4, v_5, v_3, -zz^2*v_13},{zz^7*v_16, zz^7*v_10, zz^7*v_7, zz^7*v_8, zz^7*v_4, -zz^6*v_14},{zz^7*v_13, zz^7*v_9, zz^7*v_5, zz^7*v_6, zz^7*v_3, -zz^6*v_11}};
Z = if kk === QQ then ideal(zz^8+1) else ideal(zz-3);
Z = Z + ideal(v_1, v_2, v_11, v_12, v_14, v_15);
K = matrix{{1_R},{y_1},{y_2},{y_3}};
J = trim(Z + ideal flatten entries (transpose(K)*B));
t = cpuTime(); G = gb(J, DegreeLimit=>20); stderr << toString kk << " gb grevlex " << cpuTime()-t << endl;
t = cpuTime(); E = eliminate({y_1,y_2,y_3}, J); stderr << toString kk << " elim " << cpuTime()-t << " ngens " << numgens E << endl;
);
t = cpuTime(); P = minimalPrimes J; stderr << " mp " << cpuTime()-t << " " << #P << endl;
