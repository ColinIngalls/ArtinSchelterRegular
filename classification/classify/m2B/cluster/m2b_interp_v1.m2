-- m2B step 1 by MODULAR INTERPOLATION + exact verification (QQ[zz] / Phi_N).
-- Same input/output as m2b_primes_mat.m2 (m = 0, or eta0 mode with S0).
--
-- For primes p = 1 mod N and EVERY primitive N-th root w^k mod p (k in (Z/N)^*): minimalPrimes over
-- ZZ/p with zz = w^k; each component -> monic reduced Groebner basis (GRevLex), key = (codim, degree,
-- leading monomials, zero coordinates).  Components are matched across roots and primes by key
-- (a prime p whose key multiset differs from the majority is skipped as bad / splitting).  Each
-- coefficient a = sum_{i < phi(N)} a_i zz^i: Vandermonde in the roots gives a_i mod p, CRT over the
-- primes, rational reconstruction; primes are added until two consecutive reconstructions agree.
-- EXACT verification (the interpolation only proposes): every candidate P contains I, is prime
-- (isPrime over QQ[zz]/Phi_N, a field extension), and I : P_1^inf : ... : P_r^inf = (1), so
-- V(I) = union V(P_i) and the components are the inclusion-minimal candidates.
--
-- usage: M2 --script m2b_interp.m2 <matfile> <outfile> [S0|-] [maxPrimes] [noprime]
args = drop(commandLine, 3);
matfile = args#0; outfile = args#1;
eta0 = #args > 2 and args#2 != "-"; S0 = if eta0 then value args#2 else 1;
maxPrimes = if #args > 3 then value args#3 else 8;
checkPrime = not (#args > 4 and args#4 == "noprime");
L = lines get matfile;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3;
if m > 0 and not eta0 then error "svar mode with an s variable not supported: give S0";
n = m + nc;
hasZ = N > 2;
w0 = currentTime();
stamp = () -> toString(currentTime() - w0) | " s wall";
cycStr = if hasZ then substring(4, (select(L, l -> match("^CYC ", l)))#0) else "";

buildI = (kk, zzval) -> (
    vS := getSymbol "v"; zS := getSymbol "zz";
    exact := hasZ and zzval === null;
    A := if exact then kk[zS, vS_1..vS_n] else kk[vS_1..vS_n];
    use A;
    if hasZ and not exact then zz = zzval * 1_A;
    I := if exact then ideal(value cycStr) else ideal(0_A);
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
    S := if exact then kk[zS, vS_(m+1)..vS_n] else kk[vS_(m+1)..vS_n];
    o := if exact then 1 else 0;
    toS := map(S, A, (if exact then {S_0} else {}) | toList(m:S0*1_S) | apply(nc, k -> S_(o+k)));
    (S, toS I, o)
);

units = if hasZ then select(toList(1..N-1), k -> gcd(k, N) == 1) else {1};
phi = #units;
isp = q -> q > 1 and all(toList(2..floor sqrt q), d -> q % d != 0);
nextGoodP = q -> (q = q + 1; while not (isp q and (q - 1) % N == 0) do q = q + 1; q);

-- decompose at one root; returns list of (keyString, list of HashTable exponent -> coefficient in ZZ)
decompAt = (p, wv) -> (
    (Sp, Ip, op) := buildI(ZZ/p, wv);
    Ps := minimalPrimes Ip;
    cvp := apply(nc, k -> Sp_(op + k));
    monicGB := P -> sort(apply(flatten entries gens gb P, g -> g * (1 / leadCoefficient g)), g -> first exponents leadMonomial g);
    keyOf := P -> toString (codim P, degree P, apply(monicGB P, g -> first exponents leadMonomial g),
        select(toList(0..nc-1), k -> cvp#k % P == 0));
    ks := apply(Ps, keyOf);
    -- components with equal keys cannot be matched across roots/primes: interpolate their
    -- INTERSECTION (canonical) instead; the exact step decomposes it again
    apply(unique ks, ky -> (
        grp := select(toList(0..#Ps-1), i -> ks#i == ky);
        Q := if #grp == 1 then Ps#(grp#0) else intersect apply(grp, i -> Ps#i);
        G := monicGB Q;
        data := apply(G, g -> hashTable apply(terms g, t -> (first exponents t, lift(leadCoefficient t, ZZ))));
        (ky | " x" | toString(#grp), data)))
);

-- per prime: all roots, consistency check, Vandermonde -> per component/poly/monomial the vector a mod p
runPrime = p -> (
    wv := if hasZ then (
        T := (ZZ/p)[getSymbol "zz"]; use T; cycT := value cycStr;
        first select(toList(1..p-1), a -> sub(cycT, {T_0 => a*1_T}) == 0)) else 1;
    rootsK := apply(units, k -> (wv^k) % p);
    tp := cpuTime();
    D := apply(rootsK, r -> decompAt(p, r));
    keysets := apply(D, d -> sort apply(d, first));
    ok := all(keysets, ks -> ks == keysets#0) and #unique(keysets#0) == #(keysets#0);
    stderr << "PRIME " << p << " roots " << #rootsK << " comps " << toString apply(D, length)
        << (if ok then " consistent" else " INCONSISTENT") << " (" << (cpuTime() - tp) << " s cpu)" << endl;
    if not ok then return null;
    V := matrix apply(rootsK, r -> apply(phi, i -> (r^i % p) * 1_(ZZ/p)));
    Vinv := inverse V;
    res := new MutableHashTable;
    for ky in keysets#0 do (
        dat := apply(D, d -> (first select(d, x -> x#0 == ky))#1);   -- per root: list of polys
        npol := #(dat#0);
        if any(dat, x -> #x != npol) then return null;
        res#ky = apply(npol, j -> (
            mons := unique flatten apply(dat, x -> keys x#j);
            hashTable apply(mons, e -> (
                vals := transpose matrix {apply(dat, x -> (if (x#j)#?e then (x#j)#e else 0) * 1_(ZZ/p))};
                a := Vinv * vals;
                (e, apply(phi, i -> lift(a_(i,0), ZZ)))))));
    );
    (keysets#0, res)
);

crt2 = (a, b, m1, m2) -> (
    -- x = a mod m1, x = b mod m2 (coprime), 0 <= x < m1*m2
    u := (gcdCoefficients(m1, m2))#1;                -- u*m1 + v*m2 = 1
    (a + m1 * (((b - a) * u) % m2)) % (m1 * m2)
);
ratrec = (x, M) -> (
    -- n/d = x mod M with |n|, d <= sqrt(M/2); null if none
    b := floor sqrt(M // 2);
    r0 := M; r1 := x % M; t0 := 0; t1 := 1;
    while r1 > b do (q := r0 // r1; (r0, r1) = (r1, r0 - q*r1); (t0, t1) = (t1, t0 - q*t1));
    if abs t1 > b or t1 == 0 then return null;
    if gcd(r1, t1) != 1 then return null;
    r1 / t1
);

-- main loop over primes
p = 2^15 + 1; while not (isp p and (p - 1) % N == 0) do p = p + 1;
results = {};       -- list of (p, keys, res)
refKeys = null; refN = 0;
recon = null; prevRecon = null; Mod = 1; acc = null;
nPrimes = 0; tries = 0;
while nPrimes < maxPrimes and tries < 3 * maxPrimes do (
    tries = tries + 1;
    rp := runPrime p;
    if rp =!= null then (
        nComp := sum apply(rp#0, k -> value last separate("x", k));
        if refKeys =!= null and rp#0 != refKeys and nComp < refN then (
            stderr << "  prime " << p << " has fewer components (" << nComp << " < " << refN << "): new reference" << endl;
            refKeys = null; acc = null; prevRecon = null; recon = null; Mod = 1; nPrimes = 0);
        if refKeys === null then (refKeys = rp#0; refN = nComp);
        if rp#0 != refKeys then stderr << "  prime " << p << " has a different component set: skipped" << endl
        else (
            nPrimes = nPrimes + 1;
            res := rp#1;
            -- CRT accumulate
            if acc === null then (acc = new MutableHashTable; for ky in refKeys do acc#ky = apply(res#ky, h -> new MutableHashTable from apply(keys h, e -> (e, h#e))); Mod = p)
            else (
                for ky in refKeys do (
                    scan(#(res#ky), j -> (
                        h := res#ky#j; A := acc#ky#j;
                        scan(unique(keys h | keys A), e -> (
                            new0 := if h#?e then h#e else toList(phi:0);
                            old0 := if A#?e then A#e else toList(phi:0);
                            A#e = apply(phi, i -> crt2(old0#i, new0#i, Mod, p))))));
                );
                Mod = Mod * p;
            );
            -- reconstruct
            recon = new MutableHashTable; good := true;
            for ky in refKeys do recon#ky = apply(acc#ky, A -> hashTable apply(keys A, e -> (
                rr := apply(A#e, x -> ratrec(x, Mod)); if any(rr, x -> x === null) then good = false; (e, rr))));
            stable := good and prevRecon =!= null and all(refKeys, ky -> all(#(recon#ky), j -> (recon#ky#j) === (prevRecon#ky#j)));
            stderr << "  CRT " << nPrimes << " primes (" << floor(log(2, Mod)) << " bits): " << (if not good then "no reconstruction yet" else if stable then "STABLE" else "reconstructed") << " " << stamp() << endl;
            if stable then break;
            prevRecon = if good then recon else null;
        );
    );
    p = nextGoodP p;
);
if prevRecon === null or recon === null then error "interpolation did not stabilise";

-- exact candidates
(Sx, Ix, ox) = buildI(QQ, null);
cvx = apply(nc, k -> Sx_(ox + k));
use Sx;
cycI = if hasZ then ideal(value cycStr) else ideal(0_Sx);
toPoly = h -> sum apply(keys h, e -> (sum apply(phi, i -> (h#e)#i * (if hasZ then Sx_0^i else 1_Sx))) * product apply(nc, k -> cvx#k ^ (e#k)));
cands = flatten apply(refKeys, ky -> (
    Q := cycI + ideal apply(recon#ky, toPoly);
    if match(" x1$", ky) then {Q} else (
        tq := cpuTime(); Qs := minimalPrimes Q;
        stderr << "  group " << substring(0, 40, ky) << ": exact minimalPrimes -> " << #Qs << " (" << (cpuTime() - tq) << " s cpu)" << endl;
        Qs)));
stderr << "CANDIDATES " << #cands << " " << stamp() << endl;

-- exact verification
tv = cpuTime();
scan(#cands, i -> if not isSubset(Ix, cands#i) then error("candidate " | toString i | " does not contain I"));
stderr << "VERIFY contains I: ok (" << (cpuTime() - tv) << " s cpu)" << endl;
if checkPrime then (
    tv = cpuTime();
    scan(#cands, i -> if not isPrime cands#i then error("candidate " | toString i | " not prime"));
    stderr << "VERIFY prime: ok (" << (cpuTime() - tv) << " s cpu)" << endl;
);
tv = cpuTime();
J = Ix;
scan(sort(toList(0..#cands-1), i -> codim cands#i), i -> if J != ideal(1_Sx) then (
    tl := cpuTime(); J = saturate(J, cands#i);
    stderr << "  SAT " << i << ": " << (if J == ideal(1_Sx) then "UNIT" else toString numgens J | " gens") << " (" << (cpuTime() - tl) << " s cpu)" << endl));
if J != ideal(1_Sx) then error "certificate failed: V(I) is not covered by the candidates";
stderr << "VERIFY certificate V(I) = union: ok (" << (cpuTime() - tv) << " s cpu) " << stamp() << endl;
minimal = select(cands, P -> not any(cands, Q -> Q != P and isSubset(Q, P)));
f = openOut outfile;
for P in minimal do (
    f << "PRIME" << endl;
    for g in first entries gens P do f << "PG " << toString g << endl;
);
f << "DONE " << #minimal << " " << #cands << " CERTIFIED interp " << nPrimes << " primes wall " << (currentTime() - w0) << endl;
close f;
