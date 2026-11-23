p = 17; F = ZZ/p; S = F[c_1..c_17]; z = 2;
I = ideal value get "gens21.m2";
J = jacobian I;
print("codim " | toString codim I);
for r in {10, 11} do print("dim(I + minors(" | toString r | ", jac)) = " | toString dim(I + minors(r, J)));
