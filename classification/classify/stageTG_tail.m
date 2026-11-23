// ---- stage TG tail (after stageK_tail.m without quit; Mg over Ft = the generic point): the two-generator lemma
// done right.  For every coordinate pair U = span(x_i, x_j): dim R cap U(x)U = rank Mg - rank(Mg on the other 12
// columns) -- relations confined to k<x_i, x_j> after taking linear combinations, not only rows confined
// structurally (what stage B imposed).  A regular algebra (a domain) has at most one; >= 2 means x_i, x_j generate a
// finite-dimensional subalgebra.  Exact over Ft.
w2t := func< a, b | (a-1)*D + b >;
rkM := Rank(Mg);
tg := [];
for pr in [ <i, j> : i in [1..D], j in [1..D] | i lt j ] do
    W := [ w2t(a, b) : a in [pr[1], pr[2]], b in [pr[1], pr[2]] ];
    comp := [ t : t in [1..D^2] | not t in W ];
    Append(~tg, rkM - Rank(Submatrix(Mg, [1..Nrows(Mg)], comp)));
end for;
printf "TGVERDICT %o %o dims(12,13,14,23,24,34)=%o\n", label, Max(tg) le 1 select "TWO_GEN_OK" else "DEAD_TWO_GENERATOR", tg;
quit;
