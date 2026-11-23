load "glmef_lib.m";
K := Rationals();
e := SignPot(K, 3);
// negative control: f = x^3 + y^3 + z^3, A(f,2) = k<x,y,z>/(x^2,y^2,z^2): not regular
f := AssociativeArray(); for i in [1..3] do f[[i,i,i]] := K!1; end for;
print "NEG", HopfTest(K, 3, 3, 3, e, f, 8);
// positive control: f = e (polynomial ring)
print "POS", HopfTest(K, 3, 3, 3, e, e, 7);
quit;
