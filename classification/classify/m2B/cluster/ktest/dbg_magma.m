K<zz> := CyclotomicField(16);
P<y1,y2,y3,v1,v2,v3,v4,v5,v6,v7,v8,v9,v10,v11,v12,v13,v14,v15,v16> := PolynomialRing(K, 19);
B := Matrix(P, 4, 6, [v15, v10, v8, v9, v6, -zz^2*v16, v12, v7, v4, v5, v3, -zz^2*v13,
  zz^7*v16, zz^7*v10, zz^7*v7, zz^7*v8, zz^7*v4, -zz^6*v14, zz^7*v13, zz^7*v9, zz^7*v5, zz^7*v6, zz^7*v3, -zz^6*v11]);
Z := [v1, v2, v11, v12, v14, v15];
L := Matrix(P, 1, 4, [1, y1, y2, y3]);
I := ideal<P | Z cat Eltseq(L*B)>;
t := Cputime(); C := RadicalDecomposition(I); print "chart decomp", Cputime(t), #C;
t := Cputime(); E := [ EliminationIdeal(Q, 3) : Q in C ]; print "elim", Cputime(t);
t := Cputime(); D := RadicalDecomposition(ideal<P | Z cat Minors(B, 4)>); print "direct decomp", Cputime(t), #D;
quit;
