// tg_filter.m: two-generator lemma on the relation SPACE, for stage B / the importers.
// A regular algebra has at most one relation in k<x_i, x_j> for every pair: dim R cap U(x)U <= 1, U = span(x_i, x_j),
// i.e. rank(M on the 12 columns outside U(x)U) >= rank M - 1.  On a prime Q the generic rank is computed block by
// block (M is block diagonal: Blocks = <rows, cols>, r = block ranks): deficit = sum_i (r_i - rank_Q(B_i restricted)),
// rank_Q = the largest k with a k-minor not in Q.  Deficit >= 2 for some pair => the component is dropped
// (an open condition, so a filter -- the old M2TWO / two0 minors only covered rows structurally confined to the pair).
function TwoGenDeficit(Mx, Blks, r, Q)
    worst := 0; wpair := [];
    for pr in [ <a, b> : a in [1..4], b in [1..4] | a lt b ] do
        W := [ 4*(x-1) + y : x in [pr[1], pr[2]], y in [pr[1], pr[2]] ];
        tot := 0;
        for i in [1..#Blks] do
            if r[i] eq 0 then continue; end if;
            cols := [ cc : cc in Blks[i][2] | not cc in W ];
            if #cols eq #Blks[i][2] then continue; end if;          // block untouched by this pair
            sub := Submatrix(Mx, Blks[i][1], cols);
            rk := 0;
            for k in [Min([r[i], #cols, #Blks[i][1]])..1 by -1] do
                if exists{ mm : mm in Minors(sub, k) | NormalForm(mm, Q) ne 0 } then rk := k; break; end if;
            end for;
            tot +:= r[i] - rk;
            if tot ge 2 then break; end if;
        end for;
        if tot gt worst then worst := tot; wpair := [ pr[1], pr[2] ]; end if;
        if worst ge 2 then break; end if;
    end for;
    return worst, wpair;
end function;
