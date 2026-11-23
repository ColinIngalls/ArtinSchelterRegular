-- m2B step 1, EXACT, by coordinate splitting guided by a mod-p decomposition.
-- Same input/output as m2b_primes_mat.m2 (rank-4 strata, m = 0, or eta0 mode with S0).
--
-- Correctness (exact, the mod-p run only steers): for an ideal J and a variable c, every minimal
-- prime P of J is a minimal prime of J : c^inf (if c notin P) or of J + (c) (if c in P).  So the
-- leaves of a binary tree of such splits, leaf ideal = (I + c_Z) : (prod c_F)^inf (Z = variables
-- set to 0, F = variables assumed nonzero on the path), give a set of primes containing all minimal
-- primes of I; every leaf prime contains I, so the inclusion-minimal ones are exactly minPrimes(I).
-- The mod-p primes (ZZ/p, zz = a root of the cyclotomic polynomial) pick the split variables: we
-- split until each leaf is consistent with at most one mod-p support pattern.
--
-- usage: M2 --script m2b_split.m2 <matfile> <outfile> [S0|-] [p|0] [full|coarse] [K M]
args = drop(commandLine, 3);
matfile = args#0; outfile = args#1;
eta0 = #args > 2 and args#2 != "-"; S0 = if eta0 then value args#2 else 1;
L = lines get matfile;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3;
if m > 0 and not eta0 then error "svar mode with an s variable not supported: give S0";
full = #args > 4 and args#4 == "full";   -- split until every variable is decided (leaves = torus parts)
-- parallel parts: args 6, 7 = K M -> only leaves j with j % M == K; the part file keeps ALL leaf primes
-- (no minimality filter: merge the parts with m2b_split_merge.m2)
partK = if #args > 6 then value args#5 else 0; partM = if #args > 6 then value args#6 else 1;
charP = if #args > 3 and args#3 != "0" then value args#3 else (
    isp := n -> n > 1 and all(toList(2..floor sqrt n), d -> n % d != 0);
    q := 30001; while not (isp q and (q - 1) % N == 0) do q = q + 1; q);
n = m + nc;
w0 = currentTime();

-- build I in ring A over coefficient ring kk (QQ or ZZ/p); returns the ideal in QQ[zz, c] or kk[c]
buildI = (kk, zzval) -> (
    vS := getSymbol "v"; zS := getSymbol "zz";
    A := if N > 2 and zzval === null then kk[zS, vS_1..vS_n] else kk[vS_1..vS_n];
    use A;
    if N > 2 and zzval =!= null then zz = zzval * 1_A;
    I := if N > 2 and zzval === null then ideal(value substring(4, (select(L, l -> match("^CYC ", l)))#0)) else ideal(0_A);
    i := 1;
    while i < #L do (
        l := L#i;
        if match("^M2BLOCK ", l) then (
            w := separate(" ", l); r := value w#2; nr := value w#3;
            B := matrix apply(nr, a -> value replace("\\[", "{", replace("\\]", "}", substring(6, L#(i+1+a)))));
            I = I + minors(r + 1, B);
            i = i + nr;
        ) else if match("^M2ZERO ", l) then (
            z := value replace("\\[", "{", replace("\\]", "}", substring(7, l)));
            I = I + ideal apply(z, k -> v_(m + k));
        );
        i = i + 1;
    );
    -- drop s: substitute s = S0 (eta0) -> ring in the c variables only (+ zz)
    hasZ := N > 2 and zzval === null;
    S := if hasZ then kk[zS, vS_(m+1)..vS_n] else kk[vS_(m+1)..vS_n];
    o := if hasZ then 1 else 0;
    toS := map(S, A, (if hasZ then {S_0} else {}) | toList(m:S0*1_S) | apply(nc, k -> S_(o+k)));
    (S, toS I, o)
);

-- mod-p decomposition
kp = ZZ/charP;
zzp = null;
if N > 2 then (
    cycStr = substring(4, (select(L, l -> match("^CYC ", l)))#0);
    T = kp[getSymbol "zz"]; use T; cycT = value cycStr;
    rts = select(toList(1..charP-1), a -> sub(cycT, {zz => a*1_T}) == 0);
    if #rts == 0 then error "no root of the cyclotomic polynomial mod p";
    zzp = rts#0;
);
(Sp, Ip, op) = buildI(kp, zzp);
tp = cpuTime();
Pp = minimalPrimes Ip;
stderr << "MODP p=" << charP << " primes " << #Pp << " (" << (cpuTime() - tp) << " s)" << endl;
-- support pattern of each mod-p prime: set of c indices (0-based) lying in it
cvarsP = apply(nc, k -> Sp_(op + k));
supp = apply(Pp, P -> set select(toList(0..nc-1), k -> cvarsP#k % P == 0));
stderr << "supports: " << toString apply(supp, s -> #s) << endl;

-- exact ring
(Sx, Ix, ox) = buildI(QQ, null);
cvars = apply(nc, k -> Sx_(ox + k));

-- recursion over (Z, F): pats = mod-p supports consistent with Z subset supp, F disjoint from supp
leaves = {};
split = (Z, F, pats) -> (
    und := toList(set(0..nc-1) - set Z - set F);
    if #pats == 0 or #und == 0 or (not full and #pats <= 1) then (leaves = append(leaves, (Z, F)); return;);
    -- choose the undecided variable splitting the patterns most evenly
    cand := if full then und else select(und, k -> (a := #select(pats, s -> s#?k); a > 0 and a < #pats));
    if #cand == 0 then (leaves = append(leaves, (Z, F)); return;);
    best := first sort(cand, k -> abs(2 * #select(pats, s -> s#?k) - #pats));
    split(append(Z, best), F, select(pats, s -> s#?best));
    split(Z, append(F, best), select(pats, s -> not s#?best));
);
split({}, {}, supp);
stderr << "leaves " << #leaves << endl;

t0 = cpuTime();
found = {};
scan(select(#leaves, j -> j % partM == partK), j -> (
    (Z, F) := leaves#j;
    tl := cpuTime();
    J := Ix + ideal(apply(Z, k -> cvars#k) | {0_Sx});
    if #F > 0 then J = saturate(J, product apply(F, k -> cvars#k));
    Ps := if J == ideal(1_Sx) then {} else minimalPrimes J;
    stderr << "LEAF " << j << " Z=" << toString Z << " F=" << toString F << " primes " << #Ps
        << " (" << (cpuTime() - tl) << " s)" << endl;
    found = found | Ps;
));
-- dedup + inclusion-minimal
dedupL = {}; scan(found, P -> if not any(dedupL, Q -> Q == P) then dedupL = append(dedupL, P)); found = dedupL;
minimal = if partM > 1 then found else select(found, P -> not any(found, Q -> Q != P and isSubset(Q, P)));
t1 = cpuTime();
f = openOut outfile;
for p in minimal do (
    f << "PRIME" << endl;
    for g in first entries gens p do f << "PG " << toString g << endl;
);
f << "DONE " << #minimal << " " << #found << " " << (t1 - t0) << " wall " << (currentTime() - w0) << endl;
close f;
