// run via run_all.sh (copies out/<name>.m to CUR.m): reload it in a fresh session and check
// that the Nakayama automorphism is diagonal with the recorded eta, and that the
// Hilbert series is 1/(1-t)^4 through degree 4.
SetColumns(0);
load "NakayamaQuiet.m";
load "CUR.m";
M := nakayamaAut(Alg);
ok1 := IsDiagonal(M) and [ M[i,i] : i in [1..4] ] eq Eta;
GB := GroebnerBasis(Rels, 4);
dims := [ #[ w : w in Monomials(&+[ FA | m : m in [ &*[ FA | FA.i : i in s ] : s in CartesianPower([1..4], d) ] ]) | NormalForm(w, GB) eq w ] : d in [2..4] ];
ok2 := dims eq [10, 20, 35];
printf "VERIFY %o diagonal_eta=%o hilbert=%o %o\n", name, ok1, dims, ok1 and ok2 select "OK" else "FAIL";
quit;
