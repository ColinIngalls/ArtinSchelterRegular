F = toField(QQ[zz]/(zz^8+1));
R = F[v_1..v_16, y_1..y_3];
B = matrix{{v_15, v_10, v_8, v_9, v_6, -zz^2*v_16},{v_12, v_7, v_4, v_5, v_3, -zz^2*v_13},{zz^7*v_16, zz^7*v_10, zz^7*v_7, zz^7*v_8, zz^7*v_4, -zz^6*v_14},{zz^7*v_13, zz^7*v_9, zz^7*v_5, zz^7*v_6, zz^7*v_3, -zz^6*v_11}};
Z = ideal(v_1, v_2, v_11, v_12, v_14, v_15);
K = matrix{{1_R},{y_1},{y_2},{y_3}};
J = trim(Z + ideal flatten entries (transpose(K)*B));
t = cpuTime(); E = eliminate({y_1,y_2,y_3}, J); stderr << "elim " << cpuTime()-t << " ngens " << numgens E << endl;
t = cpuTime(); P = minimalPrimes J; stderr << "mp " << cpuTime()-t << " " << #P << endl;
t = cpuTime(); Pd = minimalPrimes(Z + minors(4, B)); stderr << "direct over F " << cpuTime()-t << " " << #Pd << endl;
