-- m2B step 1, EXACT: candidate components from the mod-p support patterns + saturation certificate.
-- Same input/output as m2b_primes_mat.m2 / m2b_split.m2 (m = 0, or eta0 mode with S0).
--
-- 1. minimalPrimes over ZZ/p (p = 1 mod N, zz = a root of the cyclotomic polynomial): support
--    pattern Z = {k : c_k in P} of every mod-p prime P (only used to choose what to compute).
-- 2. For each distinct pattern Z, exactly over QQ[zz]: (I + c_Z) : (prod_{k notin Z} c_k)^inf,
--    minimalPrimes -> candidate primes (each contains I).
-- 3. Certificate: J := I, then J := J : P^inf for every candidate P.  Lemma: for a prime P
--    containing I, minPrimes(I) is contained in minPrimes(I : P^inf) union {P}.  So
--    minPrimes(I) is contained in candidates union minPrimes(J_final); if J_final = (1), the
--    components are exactly the inclusion-minimal candidates.  Otherwise minimalPrimes(J_final)
--    is computed and added (still exact), and its primes are reported as MISSED.
--
-- usage: M2 --script m2b_satcert.m2 <matfile> <outfile> [S0|-] [p|0]
args = drop(commandLine, 3);
matfile = args#0; outfile = args#1;
eta0 = #args > 2 and args#2 != "-"; S0 = if eta0 then value args#2 else 1;
L = lines get matfile;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3;
if m > 0 and not eta0 then error "svar mode with an s variable not supported: give S0";
charP = if #args > 3 and args#3 != "0" then value args#3 else (
    isp := n -> n > 1 and all(toList(2..floor sqrt n), d -> n % d != 0);
    q := 30001; while not (isp q and (q - 1) % N == 0) do q = q + 1; q);
n = m + nc;
w0 = currentTime();
stamp = () -> toString(currentTime() - w0) | " s wall";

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
    hasZ := N > 2 and zzval === null;
    S := if hasZ then kk[zS, vS_(m+1)..vS_n] else kk[vS_(m+1)..vS_n];
    o := if hasZ then 1 else 0;
    toS := map(S, A, (if hasZ then {S_0} else {}) | toList(m:S0*1_S) | apply(nc, k -> S_(o+k)));
    (S, toS I, o)
);

-- 1. mod p
kp = ZZ/charP;
zzp = null;
if N > 2 then (
    T = kp[getSymbol "zz"]; use T; cycT = value substring(4, (select(L, l -> match("^CYC ", l)))#0);
    rts = select(toList(1..charP-1), a -> sub(cycT, {T_0 => a*1_T}) == 0);
    if #rts == 0 then error "no root of the cyclotomic polynomial mod p";
    zzp = rts#0;
);
(Sp, Ip, op) = buildI(kp, zzp);
Pp = minimalPrimes Ip;
cvarsP = apply(nc, k -> Sp_(op + k));
pats = unique apply(Pp, P -> sort select(toList(0..nc-1), k -> cvarsP#k % P == 0));
stderr << "MODP p=" << charP << " primes " << #Pp << " patterns " << #pats << " (" << stamp() << ")" << endl;

-- 2. exact pattern leaves
(Sx, Ix, ox) = buildI(QQ, null);
cvars = apply(nc, k -> Sx_(ox + k));
cands = {};
scan(#pats, j -> (
    Z := pats#j; F := toList(set(0..nc-1) - set Z);
    tl := cpuTime();
    J := Ix + ideal(apply(Z, k -> cvars#k) | {0_Sx});
    if #F > 0 then J = saturate(J, product apply(F, k -> cvars#k));
    Ps := if J == ideal(1_Sx) then {} else minimalPrimes J;
    stderr << "PATTERN " << j << " Z=" << toString Z << " primes " << #Ps << " (" << (cpuTime() - tl) << " s cpu)" << endl;
    cands = cands | Ps;
));
dedup = L0 -> (out := {}; scan(L0, P -> if not any(out, Q -> Q == P) then out = append(out, P)); out);
cands = dedup cands;
cands = select(cands, P -> not any(cands, Q -> Q != P and isSubset(Q, P)));
stderr << "CANDIDATES " << #cands << " codims " << toString apply(cands, codim) << " (" << stamp() << ")" << endl;

-- 3. saturation certificate, largest components (smallest codim) first
satOrder = sort(toList(0..#cands-1), i -> codim cands#i);
J = Ix;
scan(satOrder, i -> (
    if J != ideal(1_Sx) then (
        tl := cpuTime();
        J = saturate(J, cands#i);
        stderr << "SAT by cand " << i << " (codim " << codim cands#i << ", " << numgens cands#i << " gens): "
            << (if J == ideal(1_Sx) then "UNIT" else toString(numgens J) | " gens") << " (" << (cpuTime() - tl) << " s cpu)" << endl;
    );
));
missed = {};
if J == ideal(1_Sx) then stderr << "CERTIFIED: V(I) = union of the candidates (" << stamp() << ")" << endl else (
    missed = minimalPrimes J;
    stderr << "NOT UNIT: " << #missed << " further primes (MISSED by the mod-p patterns)" << endl;
    scan(missed, P -> stderr << "MISSED " << toString first entries gens P << endl);
);
allP = dedup(cands | missed);
minimal = select(allP, P -> not any(allP, Q -> Q != P and isSubset(Q, P)));
f = openOut outfile;
for p in minimal do (
    f << "PRIME" << endl;
    for g in first entries gens p do f << "PG " << toString g << endl;
);
f << "DONE " << #minimal << " " << #allP << " " << (if #missed == 0 then "CERTIFIED" else "MISSED " | toString(#missed)) << " wall " << (currentTime() - w0) << endl;
close f;
