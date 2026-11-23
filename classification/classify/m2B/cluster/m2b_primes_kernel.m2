-- m2B step 1 with the KERNEL PARAMETRIZATION of block-rank conditions
-- (fromClaude/stageB_speedups_gauge_kernel.md, sec. 2), on the matrix form (mats/J.mat).
-- Same input/output as m2b_primes_mat.m2, but for the chosen blocks the (r+1)-minors of B
-- are replaced, on each standard affine chart J of the Grassmannian of (dim-k) kernels, by
--     B(c) * K_J(Y) = 0        (right kernel, k = ncols - r)    or
--     L_J(Y)^T * B(c) = 0      (left kernel,  k = nrows - r),
-- K_J = identity on the rows J, free variables Y on the other r rows.
-- rank B <= r  <=>  ker B has a k-dim subspace  <=>  some chart has a solution Y, so the union
-- over charts (and over the product of charts of several blocks) of the images is the locus.
-- Per chart tuple: (saturate by s), minimalPrimes over (c, Y), eliminate Y from each prime.
-- Finally keep the inclusion-minimal primes over all charts (dedup by equality).
--
-- usage: M2 --script m2b_primes_kernel.m2 <matfile> <outfile> [S0|-] [blocks] [stepOrder]
--   S0     : number => s = S0 (eta0 mode, as m2b_primes_mat.m2); "-" => s variable (svar)
--   blocks : "auto" (default: kernel form for blocks with r >= 3), "all", "none", or a
--            comma list of block numbers (as in the M2BLOCK lines), e.g. "1" or "1,3"
--   stepOrder  : "decomp" (default: minimalPrimes over (c,Y), then eliminate Y per prime) or
--            "elim" (eliminate Y from the chart ideal first, then minimalPrimes in c)
--   p      : 0 (default, exact over QQ) or a prime p = 1 mod N: ZZ/p with zz = a root of the
--            cyclotomic polynomial -- TIMING PROBE ONLY, results are not exact
-- A line "CHART <tuple> <#primes> <cpu s>" per chart tuple goes to stderr.
args = drop(commandLine, 3);
matfile = args#0; outfile = args#1;
eta0 = #args > 2 and args#2 != "-"; S0 = if eta0 then value args#2 else 1;
blockSpec = if #args > 3 then args#3 else "auto";
stepOrder = if #args > 4 then args#4 else "decomp";
charP = if #args > 5 then value args#5 else 0;   -- > 0: work over ZZ/p (TIMING PROBE ONLY, not exact)
kk = if charP == 0 then QQ else ZZ/charP;
L = lines get matfile;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3;
n = m + nc;
R0 = if N > 2 then kk[zz, v_1..v_n] else kk[v_1..v_n];
use R0;
cycl = select(L, l -> match("^CYC ", l));
cyc0 = if N > 2 then value substring(4, cycl#0) else 0_R0;
-- mod p: zz := a root of the cyclotomic polynomial in ZZ/p (p = 1 mod N needed)
if charP > 0 and N > 2 then (
    rts := select(toList(1..charP-1), a -> sub(cyc0, {zz => a*1_R0}) == 0);
    if #rts == 0 then error("no root of the cyclotomic polynomial mod " | toString charP);
    cyc0 = zz - rts#0);
blocks = {};    -- list of (number, r, matrix over R0)
zeros = {};
i = 1;
while i < #L do (
    l = L#i;
    if match("^M2BLOCK ", l) then (
        w = separate(" ", l); r = value w#2; nr = value w#3;
        B = matrix apply(nr, a -> value replace("\\[", "{", replace("\\]", "}", substring(6, L#(i+1+a)))));
        blocks = append(blocks, (value w#1, r, B));
        i = i + nr;
    ) else if match("^M2ZERO ", l) then (
        z = value replace("\\[", "{", replace("\\]", "}", substring(7, l)));
        zeros = zeros | apply(z, k -> v_(m + k));
    );
    i = i + 1;
);
-- which blocks get the kernel form
useK = b -> (
    if blockSpec == "auto" then b#1 >= 3
    else if blockSpec == "all" then true
    else if blockSpec == "none" then false
    else member(b#0, apply(separate(",", blockSpec), value)));
-- side: right kernel (k = nc - r, Y r x k, C(nc,k) charts) or left (k = nr - r)
kinfo = {};     -- (block index in blocks, side, k, rows of K, #Y vars)
yCount = 0;
for bi from 0 to #blocks - 1 do if useK blocks#bi then (
    b = blocks#bi; r = b#1; B = b#2;
    kr = numcols B - r; kl = numrows B - r;
    costR = (binomial(numcols B, kr), r * kr); costL = (binomial(numrows B, kl), r * kl);
    side = if costL < costR then "left" else "right";
    k = if side == "right" then kr else kl;
    sz = if side == "right" then numcols B else numrows B;
    kinfo = append(kinfo, (bi, side, k, sz, yCount));
    yCount = yCount + r * k;
);
-- working ring: c (without s in eta0 mode), then Y
cvars = if eta0 then toList(v_(m+1)..v_n) else toList(v_1..v_n);
T = if N > 2 then kk[zz, cvars, y_1..y_(max(yCount,1))] else kk[cvars, y_1..y_(max(yCount,1))];
Tc = if N > 2 then kk[zz, cvars] else kk[cvars];
o = if N > 2 then 1 else 0;
toT = map(T, R0, (if N > 2 then {T_0} else {}) |
    (if eta0 then toList(m:S0*1_T) | apply(nc, k -> T_(o+k)) else apply(n, k -> T_(o+k))));
nCv = #cvars;
yv = j -> T_(o + nCv + j);           -- j-th Y variable (0-based)
Yvars = apply(yCount, j -> yv j);
toTc = map(Tc, T, (if N > 2 then {Tc_0} else {}) | apply(nCv, k -> Tc_(o+k)) | toList(max(yCount,1):0_Tc));
-- fixed part of the ideal: cyclotomic, zeros, minors of the non-kernel blocks
Ifix = ideal(toT cyc0) + ideal(apply(zeros, z -> toT z));
for bi from 0 to #blocks - 1 do if not useK blocks#bi then
    Ifix = Ifix + minors(blocks#bi#1 + 1, toT blocks#bi#2);
sProd = if (not eta0) and m > 0 then product apply(m, j -> T_(o+j)) else 1_T;
-- chart equations for kernel block (info ki) and chart J (list of k positions)
chartEqs = (ki, J) -> (
    (bi, side, k, sz, y0) := ki;
    r := blocks#bi#1; B := toT blocks#bi#2;
    others := select(toList(0..sz-1), p -> not member(p, J));
    -- K: sz x k, row J#a = e_a, row others#b = Y row b
    K := matrix apply(sz, p -> (
        if member(p, J) then (a := position(J, q -> q == p); apply(k, c -> if c == a then 1_T else 0_T))
        else (b := position(others, q -> q == p); apply(k, c -> yv(y0 + b*k + c)))));
    E := if side == "right" then B * K else transpose(K) * B;
    ideal flatten entries E);
chartLists = apply(kinfo, ki -> subsets(toList(0..ki#3-1), ki#2));
tuples = if #kinfo == 0 then {{}} else fold((acc, cl) -> flatten apply(acc, t -> apply(cl, J -> append(t, J))),
    {{}}, chartLists);
stderr << "kernel blocks: " << toString apply(kinfo, ki -> (blocks#(ki#0)#0, blocks#(ki#0)#1, ki#1, ki#2))
    << "  Y vars " << yCount << "  chart tuples " << #tuples << endl;
t0 = cpuTime(); w0 = currentTime();
found = {};     -- primes in Tc
for t in tuples do (
    tc := cpuTime();
    stderr << "chart " << toString t << " ..." << endl;
    I := Ifix;
    for a from 0 to #kinfo - 1 do I = I + chartEqs(kinfo#a, t#a);
    if sProd != 1_T then I = saturate(I, sProd);
    Ps := {};
    if I != ideal(1_T) then (
        if stepOrder == "elim" then (
            E := if yCount > 0 then eliminate(Yvars, I) else I;
            Ps = minimalPrimes toTc E;
        ) else (
            Ps = apply(minimalPrimes I, P -> toTc(if yCount > 0 then eliminate(Yvars, P) else P));
        );
    );
    stderr << "CHART " << toString t << " " << #Ps << " " << (cpuTime() - tc) << endl;
    for P in Ps do if not any(found, Q -> Q == P) then found = append(found, P);
);
-- inclusion-minimal primes
minimal = select(found, P -> not any(found, Q -> Q != P and isSubset(Q, P)));
t1 = cpuTime();
f = openOut outfile;
for p in minimal do (
    f << "PRIME" << endl;
    for g in first entries gens p do f << "PG " << toString g << endl;
);
f << "DONE " << #minimal << " " << #found << " " << (t1 - t0) << " wall " << (currentTime() - w0) << endl;
close f;
