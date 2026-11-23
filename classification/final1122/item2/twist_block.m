// ---- TWIST block (final1122 item 2, 2026-11-22): replace A by its Zhang twist A^g, g = diag(TWG) a graded automorphism
// of A (diagonal, commuting with eta).  A^g has relations sum c_ab x_a g^-1(x_b): coefficient of x_a x_b times g_b^-1.
// Check that g is an automorphism: (g(x)g) R = R, i.e. rank [Mg ; Mg diag(g_a g_b)] = rank Mg.
gv := [ Ft!x : x in TWG ];
Mg2 := Matrix(Ft, NR, D^2, [ Mg[i, j] * gv[(j-1) div D + 1] * gv[(j-1) mod D + 1] : j in [1..D^2], i in [1..NR] ]);
twaut := Rank(VerticalJoin(Mg, Mg2)) eq Rank(Mg);
printf "TWIST %o g=%o automorphism=%o\n", label, TWG, twaut;
assert twaut;
Mg := Matrix(Ft, NR, D^2, [ Mg[i, j] / gv[(j-1) mod D + 1] : j in [1..D^2], i in [1..NR] ]);
Eg := EchelonForm(Mg);
printf "TWIST %o twisted relation matrix rank %o\n", label, Rank(Mg);
