S = QQ[c_1..c_17, z, MonomialOrder => {GRevLex => 17, GRevLex => 1}];
I = ideal value get "gens110.m2" + ideal(z^4 + 1);
t = cpuTime(); G = gb(I); print("GB done " | toString(cpuTime() - t) | "s, " | toString numcols gens G | " elements");
