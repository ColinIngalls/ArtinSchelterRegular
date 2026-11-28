-- S_{d,i} (BI, diagonalised: eta = (-1,-1,1,1)) : is S_{d,i}(v) ~ S_{d,j}(v) (same parameters), and is S_{d,i}(v)
-- isomorphic to SOME member S_{d,j}(u)?  g in C_eta = GL2 x GL2 (blocks {x1,x2}, {x3,x4}); GL4 cross-check.
load "isolib.m2";
setRandomSeed 2;
Sd = {relAlgebraSd1, relAlgebraSd2, relAlgebraSd3, relAlgebraSd4, relAlgebraSd5, relAlgebraSd6};
gl22 = {{0,1},{2,3}}; gl4 = {{0,1,2,3}};
for t from 1 to 2 do (
    v := apply(4, i -> random kk);
    pr'("point (alpha,beta,d1,d2) = " | toString v);
    for i from 0 to 5 do for j from 0 to 5 do (
        (S, I) := isoIdeal((Sd#i) toSequence v, Sd#j, v, 0, gl22);
        report("  same params  S" | toString(i+1) | " ~ S" | toString(j+1) | ", GL2xGL2", S, I));
    );
