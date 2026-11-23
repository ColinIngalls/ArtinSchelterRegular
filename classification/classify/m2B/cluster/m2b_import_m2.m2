-- M2 replacement for the Magma import of FINAL primes (m2b_import_final_tail.m), only for m = 0
-- (no s) combos.  Reads the final primes (QQ[zz, v]
-- with Phi_N, as written by m2b_interp*.m2 / m2b_step2.m2), works over K = Q(zeta_N) and writes a
-- normal stage-B log: for each prime Q (maximal ones, unit ideals dropped):
--   skip if dim Q <= 0; skip if some block with r_i > 0 has all r_i x r_i minors in Q ("low": rank
--   < r_i there, it belongs to a smaller combo); else COMP <id> <combo> <ci> dim=<nc - codim>
--   zero=[k : c_k in Q] and GEN lines (Groebner basis over K, in Magma syntax c[k], z).
-- Blocks: one M2BLOCK per dual pair (the partner has the same rank function), r = its rank.
-- (two-generator filter: needs mats/J.tg from make_tg.sh J; logged as skipped otherwise)
-- usage: M2 --script m2b_import_m2.m2 <matfile> <final primes> <stratum id> <combo string> <outlog>
args = drop(commandLine, 3);
L = lines get args#0; pfile = args#1; sid = args#2; combo = args#3; outlog = args#4;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3;
if m != 0 then error "only for strata without s (m = 0)";
n = m + nc; hasZ = N > 2;
t0 = cpuTime();
cycStr = if hasZ then substring(4, (select(L, l -> match("^CYC ", l)))#0) else "";
Kp = QQ[getSymbol "zz"]; use Kp;
K = if hasZ then toField(Kp / ideal(value cycStr)) else QQ;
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
-- primes: PG lines are polynomials in zz, v_k (the Phi_N generator becomes 0 in K)
PsI = {}; cur = null;
for l in lines get pfile do (
    if l == "PRIME" then (if cur =!= null then PsI = append(PsI, ideal(cur | {0_S})); cur = {})
    else if match("^PG ", l) then cur = append(cur, value substring(3, l)));
if cur =!= null then PsI = append(PsI, ideal(cur | {0_S}));
PsI = select(PsI, P -> P != ideal(1_S));
comps = select(toList(0..#PsI-1), a -> not any(#PsI, b -> b != a and isSubset(PsI#b, PsI#a) and (PsI#a != PsI#b or b < a)));
comps = apply(comps, a -> PsI#a);
toMagma = g -> (
    s := toString g;
    s = replace("v_([0-9]+)", "c[\\1]", s);
    s = replace("zz", "z", s);
    s);
f = openOut outlog;
if #tgs == 0 then f << "TWOGEN filter skipped: no " << tgfile << " (run make_tg.sh first)" << endl;
f << "STRATUM " << sid << " NC=" << nc << " ONLY combo=" << combo << " combos=1 (M2 importer, interpolation results)" << endl;
nkeep = 0;
scan(#comps, ci -> (
    Q := comps#ci;
    d := nc - codim Q;
    if d > 0 then (
        low := any(blocks, rb -> rb#0 > 0 and isSubset(minors(rb#0, rb#1), Q));
        if not low and #tgs > 0 and tgDeficit(tgs, Q) >= 2 then (f << "TWOGEN_DROP " << sid << " " << combo << " " << ci + 1 << endl; low = true);
        if not low then (
            zero := select(toList(1..nc), k -> S_(k-1) % Q == 0);
            nkeep = nkeep + 1;
            f << "COMP " << sid << " " << combo << " " << ci + 1 << " dim=" << d << " zero=" << (if #zero == 0 then "[]" else "[ " | demark(", ", apply(zero, toString)) | " ]") << endl;
            for g in first entries gens gb Q do f << "GEN " << sid << " " << combo << " " << ci + 1 << " " << toMagma g << endl;
        );
    );
));
f << "COMBO " << sid << " " << combo << " components=" << #comps << " kept=" << nkeep << " (" << (cpuTime() - t0) << "s, via Macaulay2 interpolation + M2 importer)" << endl;
f << "STRATUM " << sid << " DONE (" << (cpuTime() - t0) << "s)" << endl;
close f;
