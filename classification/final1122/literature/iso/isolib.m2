-- Graded isomorphism test of quadratic algebras A(R1) -> A(R2) mod P:
--   exists g in G (block pattern) and target parameters u with (g (x) g) R2(u) = R1 (both of dim 6).
-- Ideal: N1 * (G**G) * R2(u)^T = 0, N1 = annihilator of R1, saturated by det G and the denominators of R2(u).
-- I = 1  <=>  no isomorphism (over the algebraic closure of GF(P)).
P = 10009; kk = ZZ/P;
pr = (select(toList(2..P-1), z -> (z^3 % P) == 1))#0;   -- primitive cube root of 1
pr = pr_kk;
pr' = s -> (stdio << s << endl << flush);
p = pr;
load "rels.m2";
-- blocks: list of lists of indices (0-based) allowed to mix, e.g. {{0},{1},{2},{3}} torus, {{0,1},{2,3}} GL2xGL2
isoIdeal = (R1, R2fun, fixedU, nFree, blocks) -> (
    nG := sum(blocks, b -> (#b)^2);
    S := kk[gg_1..gg_nG, uu_1..uu_(max(nFree,1)), MonomialOrder => GRevLex];
    F := frac S;
    k := 0; Gm := mutableMatrix(F, 4, 4);
    for b in blocks do for i in b do for j in b do (k = k + 1; Gm_(i,j) = (gg_k)_F);
    G := matrix Gm;
    us := apply(fixedU, x -> if instance(x, ZZ) and x < 0 then (uu_(-x))_F else (x)_F);  -- -k = free param k
    R2 := R2fun toSequence us;
    N1 := transpose gens ker R1;   -- 10 x 16 over kk
    eqs := {}; dens := 1_S;
    for r from 0 to 5 do (
        row := R2^{r};
        dd := lcm apply(flatten entries row, e -> denominator e);
        rowS := matrix{apply(flatten entries row, e -> lift(e * dd, S))};
        dens = dens * dd;
        v := (sub(N1, S)) * (lift(G, S) ** lift(G, S)) * transpose rowS;
        eqs = eqs | flatten entries v);
    I := ideal eqs;
    I = saturate(I, lift(det G, S));
    for f in toList(factor dens)/(t -> t#0) do if first degree f > 0 then I = saturate(I, f);
    (S, I));
report = (label, S, I) -> (
    if I == ideal 1_S then pr'(label | ": I = (1)  -> NOT ISOMORPHIC")
    else pr'(label | ": I != (1), dim " | toString dim I | " degree " | toString degree I | "  -> ISOMORPHIC (solutions exist)"));
