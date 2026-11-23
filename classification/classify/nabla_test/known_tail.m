// cross-check: HH*(nabla A) of a known algebra (loaded before: K, Rels)
load "nabla_lib.m";
Dn := 4;
Rm := ZeroMatrix(K, #Rels, Dn^2);
for i in [1..#Rels] do
    cs := Coefficients(Rels[i]); ms := Monomials(Rels[i]);
    for j in [1..#cs] do w := ElementToSequence(ms[j]); Rm[i, (w[1]-1)*Dn + w[2]] +:= cs[j]; end for;
end for;
t0 := Realtime();
h, hA, img, _, _ := NablaHH(Rm, []);
printf "NABLA %o HH(nabla A) = %o  HH2(A)_0 = %o  image of HH2(A)_0 = %o (%.1os)\n", KnownName, h, hA, img, Realtime(t0);
quit;
