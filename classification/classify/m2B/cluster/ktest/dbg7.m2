kk = ZZ/17;
R = kk[v_1..v_16, y_1..y_3];
zz = 3_R;
B = matrix{{v_15, v_10, v_8, v_9, v_6, -zz^2*v_16},{v_12, v_7, v_4, v_5, v_3, -zz^2*v_13},{zz^7*v_16, zz^7*v_10, zz^7*v_7, zz^7*v_8, zz^7*v_4, -zz^6*v_14},{zz^7*v_13, zz^7*v_9, zz^7*v_5, zz^7*v_6, zz^7*v_3, -zz^6*v_11}};
Z = ideal(v_1, v_2, v_11, v_12, v_14, v_15);
K = matrix{{1_R},{y_1},{y_2},{y_3}};
J = trim(Z + ideal flatten entries (transpose(K)*B));
P = minimalPrimes J;
stderr << "chart primes " << #P << endl;
for Q in P do (
  E := eliminate({y_1,y_2,y_3}, Q);
  rk := rank sub(B, frac(R/Q));
  stderr << "  dim(c,Y) " << dim Q << "  dim image " << dim(E) - 3 << "  rank B " << rk << endl);
D = minimalPrimes(Z + minors(4, B));
stderr << "direct primes: " << toString apply(D, Q -> (dim Q - 3, rank sub(B, frac(R/Q)))) << endl;
