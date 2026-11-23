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
    apply(Ps, P -> (
        G := flatten entries gens gb P;
        G = apply(G, g -> g * (1 / leadCoefficient g));
        G = sort(G, g -> first exponents leadMonomial g);
        zs := select(toList(0..nc-1), k -> cvp#k % P == 0);
        key := toString (codim P, degree P, apply(G, g -> first exponents leadMonomial g), zs);
        data := apply(G, g -> hashTable apply(terms g, t -> (first exponents t, lift(leadCoefficient t, ZZ))));
        (key, data)))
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

p = 32803;
wv = (T := (ZZ/p)[getSymbol "zz"]; use T; cycT := value cycStr; first select(toList(1..p-1), a -> sub(cycT, {T_0 => a*1_T}) == 0));
scan(units, k -> (D := decompAt(p, (wv^k) % p); ks := sort apply(D, first); stderr << "ROOT " << k << " #keys " << #ks << " #unique " << #unique ks << endl; scan(ks, x -> stderr << "   " << x << endl)));
