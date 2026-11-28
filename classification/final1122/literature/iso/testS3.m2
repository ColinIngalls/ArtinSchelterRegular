-- Rational points of the parameter correspondence {u : S_i(v) ~ S_j(u)} at several random rational v.
load "isolib.m2";
setRandomSeed 4;
Sd = {relAlgebraSd1, relAlgebraSd2, relAlgebraSd3, relAlgebraSd4, relAlgebraSd5, relAlgebraSd6};
gl22 = {{0,1},{2,3}};
ratPts = (S, I) -> (
    us := select(gens S, x -> match("uu", toString x));
    J := eliminate(select(gens S, x -> match("gg", toString x)), I);
    T := kk[uu_1..uu_3]; J = sub(J, T);
    cs := decompose J;
    (#cs, apply(select(cs, c -> degree c == 1 and dim c == 0), c -> apply(gens T, x -> -(x % c)) /(y -> lift(-y, ZZ)))));
for t from 1 to 4 do (
    v := apply(4, i -> random kk); v = {v#0, v#1, 1_kk, v#3 / v#2};
    pr'("v = (alpha,beta,1,d2/d1) = " | toString apply(v, x -> lift(x, ZZ)));
    for i from 0 to 5 do (
        s := "";
        for j from 0 to 5 do (
            (S, I) := isoIdeal((Sd#i) toSequence v, Sd#j, {-1,-2,1_kk,-3}, 3, gl22);
            (nc, rp) := ratPts(S, I);
            s = s | "  S" | toString(j+1) | ": " | toString(#rp) | "/" | toString nc | " " | toString rp);
        pr'(" S" | toString(i+1) | "(v) ~ " | s)));
