load "glmef_lib.m";
K := Rationals();
e := SignPot(K, 4);
f := AssociativeArray(); for i in [1..4] do f[[i,i,i,i]] := K!1; end for;
print "NEG4", HopfTest(K, 4, 4, 4, e, f, 7);
print "POS4", HopfTest(K, 4, 4, 4, e, e, 6);
quit;
