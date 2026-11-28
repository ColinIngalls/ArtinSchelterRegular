-- S_{d,i}(v) ~ S_{d,j}(u) for SOME u = (alpha', beta', 1, d2')?   (relations depend on d1:d2 only)
-- and A1(v) ~ A_j(u) for SOME u = (a', b', 1, d') (orbit of v inside the A-families).
load "isolib.m2";
setRandomSeed 3;
Sd = {relAlgebraSd1, relAlgebraSd2, relAlgebraSd3, relAlgebraSd4, relAlgebraSd5, relAlgebraSd6};
gl22 = {{0,1},{2,3}}; gl4 = {{0,1,2,3}}; torus = {{0},{1},{2},{3}};
showSols = (S, I) -> if I != ideal 1_S then (
    J := eliminate(toList(gens S)/(x -> if match("gg", toString x) then x else null) - set{null}, I);
    pr'("      parameter locus: " | toString flatten entries mingens J));
v = apply(4, i -> random kk);
pr'("point (alpha,beta,d1,d2) = " | toString v);
for i from 0 to 5 do for j from 0 to 5 do (
    t0 := cpuTime();
    (S, I) := isoIdeal((Sd#i) toSequence v, Sd#j, {-1,-2,1_kk,-3}, 3, gl22);
    report("  S" | toString(i+1) | "(v) ~ S" | toString(j+1) | "(u) some u, GL2xGL2 [" | toString(cpuTime()-t0) | " s]", S, I);
    showSols(S, I));
w = apply(4, i -> random kk);
pr'("A point (a,b,c,d) = " | toString w);
A = {relOreExtTypeA1, relOreExtTypeA2, relOreExtTypeA3};
for j from 0 to 2 do (
    (S, I) := isoIdeal(relOreExtTypeA1 toSequence w, A#j, {-1,-2,1_kk,-3}, 3, gl4);
    report("  A1(w) ~ A" | toString(j+1) | "(u) some u, full GL4", S, I); showSols(S, I));
pr'("GL4 cross-check, same parameters, S_i vs S_(i+2):");
for i from 0 to 3 do (
    (S, I) := isoIdeal((Sd#i) toSequence v, Sd#(i+2), v, 0, gl4);
    report("  S" | toString(i+1) | "(v) ~ S" | toString(i+3) | "(v), GL4", S, I));
