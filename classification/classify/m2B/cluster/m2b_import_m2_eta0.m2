-- M2 replacement for the Magma eta0 import of FINAL primes (m2b_import_eta0_final_tail.m), for m = 1 strata
-- whose final primes were computed at the torsion point (s = S0 = 1, method eta0).  Companion of m2b_import_m2.m2.
-- The twist (L, e) is the one the Magma import prints ("ETA0 twist: L=4 e=[ ... ]"): with s = u^L the fibre over s
-- is u^e . (fibre over eta0), i.e. c_k = c0_k u^(e_k).
-- At eta0 (over K): maximal primes, unit ideals dropped, dim <= 0 dropped, rank-exactly filter with the M2BLOCKs at
-- v_1 = 1.  Then each kept prime Q0 is twisted to the generic fibre: Q = (Q0(c_k u^(-e_k)) + (u^L - s)) : u^inf,
-- eliminate u, : s^inf (an ideal of K[s, c] = the generic component over F = K(s)); duplicates (eta0 primes in one
-- mu_L-orbit) are dropped.  Check: every block's (r+1)-minors at symbolic s lie in Q and not all r-minors do, and
-- dim Q over F = dim Q0.  GEN lines are a Groebner basis of Q in K[s, c] (s-denominators cleared, same ideal over F)
-- in Magma syntax c[k], s1, z.
-- (two-generator filter: needs mats/J.tg from make_tg.sh J; logged as skipped otherwise)
-- usage: M2 --script m2b_import_m2_eta0.m2 <matfile> <final primes> <stratum id> <combo string> <outlog> <L> <e list>
--   e.g. ... st114_c222.mat final/st114_c222.eta0.final.primes 114 "[ 2, 2, 2 ]" out.log 4 "[2,2,2,...]"
args = drop(commandLine, 3);
L = lines get args#0; pfile = args#1; sid = args#2; combo = args#3; outlog = args#4;
Ltw = value args#5; ee = value args#6;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3;
if m != 1 then error "only for strata with one s (m = 1)";
if #ee != nc then error "e has the wrong length";
n = m + nc; hasZ = N > 2;
t0 = cpuTime();
cycStr = if hasZ then substring(4, (select(L, l -> match("^CYC ", l)))#0) else "";
Kp = QQ[getSymbol "zz"]; use Kp;
K = if hasZ then toField(Kp / ideal(value cycStr)) else QQ;
-- S: the ring of the mat / primes files (v_1 = s, v_(k+1) = c_k)
S = K[(getSymbol "v")_1..(getSymbol "v")_n]; use S;
if hasZ then zz = K_0;
blocks = {};
i = 1;
while i < #L do (
    l = L#i;
    if match("^M2BLOCK ", l) then (
        w = separate(" ", l); r = value w#2; nr = value w#3;
        B = matrix apply(nr, a -> value replace("\\[", "{", replace("\\]", "}", substring(6, L#(i+1+a)))));
        blocks = append(blocks, (r, B)); i = i + nr;
    );
    i = i + 1;
);
PsI = {}; cur = null;
for l in lines get pfile do (
    if l == "PRIME" then (if cur =!= null then PsI = append(PsI, cur); cur = {})
    else if match("^PG ", l) then cur = append(cur, value substring(3, l)));
if cur =!= null then PsI = append(PsI, cur);
-- two-generator filter (mats/J.tg from make_tg.sh): drop a prime on which, for some pair {x_a,x_b}, the relations
-- confined to k<x_a,x_b> have dimension >= 2: sum over blocks of (r_i - rank of the block restricted to the columns
-- outside {x_a,x_b}^2) >= 2.  Open condition, so a filter (the M2TWO minors only cover structurally confined rows).
tgfile = replace("\\.mat$", ".tg", args#0);
tgs = {};
if fileExists tgfile then (
    TL := lines get tgfile; j := 0;
    while j < #TL do (
        l := TL#j;
        if match("^M2TG ", l) then (
            w := separate(" ", l); nr := value w#5;
            tgs = append(tgs, ((value w#1, value w#2), value w#4,
                matrix apply(nr, a -> value replace("\\[", "{", replace("\\]", "}", substring(6, TL#(j+1+a)))))));
            j = j + nr);
        j = j + 1));
rankQ = (B, r, Q) -> (k := min(r, numrows B, numcols B); while k > 0 and isSubset(minors(k, B), Q) do k = k - 1; k);
tgDeficit = (T, Q) -> max(append(apply(unique apply(T, t -> t#0), pa -> sum(select(T, t -> t#0 == pa), t -> t#1 - rankQ(t#2, t#1, Q))), 0));
-- eta0 ring R0 = K[c] and generic ring A = K[u, s1, c] (u eliminated)
cc = getSymbol "c";
R0 = K[cc_1..cc_nc];
A = K[getSymbol "u", getSymbol "s1", cc_1..cc_nc, MonomialOrder => Eliminate 1];
uA = A_0; sA = A_1;
to0 = map(R0, S, {1_R0} | gens R0);
toA = map(A, S, {sA} | drop(gens A, 2));
PsI = apply(PsI, g -> ideal(apply(g, x -> to0 x) | {0_R0}));
PsI = select(PsI, P -> P != ideal(1_R0));
comps0 = select(toList(0..#PsI-1), a -> not any(#PsI, b -> b != a and isSubset(PsI#b, PsI#a) and (PsI#a != PsI#b or b < a)));
comps0 = apply(comps0, a -> PsI#a);
blocks0 = apply(blocks, rb -> (rb#0, to0 rb#1));
tgs0 = apply(tgs, t -> (t#0, t#1, to0 t#2));
kept0 = select(comps0, Q0 -> dim Q0 > 0 and not any(blocks0, rb -> rb#0 > 0 and isSubset(minors(rb#0, rb#1), Q0))
    and not (#tgs0 > 0 and tgDeficit(tgs0, Q0) >= 2));
f = openOut outlog;
if #tgs == 0 then f << "TWOGEN filter skipped: no " << tgfile << " (run make_tg.sh first)" << endl;
f << "STRATUM " << sid << " NC=" << nc << " ONLY combo=" << combo << " combos=1 (M2 eta0 importer, final primes)" << endl;
f << "ETA0 twist: L=" << Ltw << " e=[ " << demark(", ", apply(ee, toString)) << " ]" << endl;
f << "ETA0 comps=" << #comps0 << " kept=" << #kept0 << " (" << (cpuTime() - t0) << "s)" << endl;
-- twist g(c) -> g(c_k u^(-e_k)), times the power of u that makes it a polynomial
twist = g -> (
    ts := terms g;
    ws := apply(ts, t -> - sum(nc, k -> ee#k * (exponents t)#0#k));
    mn := min ws;
    sum(#ts, j -> sub(leadCoefficient ts#j, A) * uA^(ws#j - mn) * product(nc, k -> A_(k+2)^((exponents ts#j)#0#k))));
blocksA = apply(blocks, rb -> (rb#0, toA rb#1));
gcomps = {};
for Q0 in kept0 do (
    J := ideal(apply(first entries gens gb Q0, twist)) + ideal(uA^Ltw - sA);
    J = saturate(J, uA);
    E := ideal selectInSubring(1, gens gb J);
    E = saturate(E, sA);
    if dim E - 2 != dim Q0 then error("twist: dim mismatch " | toString(dim E - 2) | " vs " | toString dim Q0);
    for rb in blocksA do (
        if not isSubset(minors(rb#0 + 1, rb#1), E) then error "twist check: a block has rank > r on the twisted component";
        if rb#0 > 0 and isSubset(minors(rb#0, rb#1), E) then error "twist check: a block has rank < r on the twisted component";
    );
    if not any(gcomps, Q -> Q == E) then gcomps = append(gcomps, E);
);
toMagma = g -> (
    s := toString g;
    s = replace("c_([0-9]+)", "c[\\1]", s);
    s = replace("zz", "z", s);
    s);
scan(#gcomps, ci -> (
    Q := gcomps#ci;
    zero := select(toList(1..nc), k -> A_(k+1) % Q == 0);
    f << "COMP " << sid << " " << combo << " " << ci + 1 << " dim=" << (dim Q - 2) << " zero=" << (if #zero == 0 then "[]" else "[ " | demark(", ", apply(zero, toString)) | " ]") << endl;
    for g in first entries gens gb Q do (
        if any(first entries (coefficients(g, Variables => {uA}))#0, mm -> mm != 1) then error "u left in a generator";
        f << "GEN " << sid << " " << combo << " " << ci + 1 << " " << toMagma g << endl;
    );
));
f << "COMBO " << sid << " " << combo << " components=" << #gcomps << " kept=" << #gcomps << " (" << (cpuTime() - t0) << "s, via Macaulay2 at the torsion point eta0 + M2 step 2 + M2 eta0 importer)" << endl;
f << "STRATUM " << sid << " DONE (" << (cpuTime() - t0) << "s)" << endl;
close f;
