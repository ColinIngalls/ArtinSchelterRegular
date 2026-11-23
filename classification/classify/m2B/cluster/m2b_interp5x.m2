-- m2B step 1 by MODULAR INTERPOLATION + exact verification over K = Q(zeta_N).
-- Same input/output as m2b_primes_mat.m2 (m = 0, or eta0 mode with S0).  (v1: m2b_interp_v1.m2; v3 = this + prime choice for even N)
--
-- 1. For primes p = 1 mod N and EVERY primitive N-th root w^k mod p: minimalPrimes over ZZ/p
--    (zz = w^k); each component -> monic reduced Groebner basis (GRevLex);
--    key = (codim, degree, leading monomials, zero coordinates).
--    Components with equal keys ("twins", k of them) cannot be matched across roots/primes; for
--    them we interpolate matching-free data: the elementary symmetric functions e_t of a separating
--    coefficient alpha (first coefficient position where the k values differ), and for every other
--    coefficient b the weighted sums sum_j alpha_j^t b_j (t < k).
-- 2. Each value a = sum_{i<phi(N)} a_i zz^i: Vandermonde over the roots -> a_i mod p, CRT over the
--    primes, rational reconstruction; primes are added until two reconstructions agree.  A prime
--    with more components than the reference (a component splits mod p) is skipped; one with fewer
--    becomes the new reference.
-- 3. Twins over K: factor prod (T - alpha_j) over K, solve the alpha-Vandermonde for the b_j.
-- 4. EXACT verification over K (the interpolation only proposes):
--    (a) each candidate G is a Groebner basis over K (gb has the same leading monomials), is
--        c-homogeneous and contains I;
--    (b) primality by reduction: G has p-integral coefficients and reduces mod (p, zz - w) to the
--        monic GB of a mod-p PRIME with the same leading monomials (that is how G was built, at the
--        first good prime).  Then each graded piece of R[c]/P_R (R = Z[zeta] localised there) is
--        free with reduction the mod-p domain, so P is prime (nonzero homogeneous f, g =
--        pi^k * primitive, fbar gbar != 0).  Twins: the same (alpha_j distinct mod the prime).
--    (c) I : P_1^inf : ... : P_r^inf = (1), so V(I) = union V(P_i); the components are the
--        inclusion-minimal candidates.
--
-- usage: M2 --script m2b_interp5x.m2 <matfile> <outfile> <S0|-> <maxPrimes> final <treeDir> <p1,p2,...>
-- interp5x = interp5u + EXTENSION FIELDS for twin classes whose alpha-polynomial ch does not split over K
-- (Galois orbits of mod-p components: K-irreducible, not geometrically irreducible components):
--   * field L = Q(zeta_M), M = N*r: PREDICTED from the mod-p splitting pattern of ch (smallest r such that every
--     tested prime q = 1 mod M splits ch completely at every root), else the old GeomFailRetryCyclo hill climb
--     (r *= 2, 3, 4 compounding, a move kept only if ch gets more factors over L; <= 5 steps);
--   * Vandermonde over L; members whose alpha lies in K go back to K (normal candidates); the others are written
--     per Gal(L/K)-orbit to <outfile>.extM<M>.primes (+ <outfile>.extM<M>.mat: the mat with N = M, Phi_M and
--     zz -> zz^r, for m2b_import_m2.m2), summary <outfile>.ext;
--   * verification of the L-pieces: GB over L, homogeneous, contains I; primality by EXPLICIT reduction at a
--     degree-1 prime of L over a tree prime q = 1 mod M (root w_M with w_M^r = the tree's zeta_N root): the
--     monic reduced GB must equal the GB of one of the mod-q tree primes (reduction lemma over L).
-- interp5u = interp5 WITHOUT step 4(c): (a) and (b) are still proved, so every output prime is an exact
-- prime over K containing I, but completeness (V(I) = union) is NOT certified.  Output DONE line says
-- UNCERTIFIED_COVER (never CERTIFIED), so send_finals.sh does not ship it; NEVER put it in m2box final/
-- under *.final.primes (import_loop3 installs anything there).  Use with a passing m2b_cover_modp.m2 run.
args = drop(commandLine, 3);
matfile = args#0; outfile = args#1;
eta0 = #args > 2 and args#2 != "-"; S0 = if eta0 then value args#2 else 1;
maxPrimes = if #args > 3 then value args#3 else 8;
-- "final": also add the two-generator-lemma 2x2 minors (M2TWO blocks), i.e. decompose I + J directly;
-- the output is then the FINAL primes (= m2b_step2 of the step-1 primes) and needs no step 2
finalMode = #args > 4 and args#4 == "final";
-- v5: args 5, 6 = tree directory and comma-separated list of primes (the trees computed for them)
treeDir = args#5; primeList = apply(separate(",", args#6), value);
firstRoot = new MutableHashTable;
L = lines get matfile;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3;
if m > 0 and not eta0 then error "svar mode with an s variable not supported: give S0";
n = m + nc;
hasZ = N > 2;
w0 = currentTime();
stamp = () -> toString(currentTime() - w0) | " s wall";
cycStr = if hasZ then substring(4, (select(L, l -> match("^CYC ", l)))#0) else "";

-- the combo ideal over a coefficient ring kk with zz := zzval (an element of kk), in kk[c]
buildI = (kk, zzval) -> (
    vS := getSymbol "v";
    A := kk[vS_1..vS_n];
    use A;
    if hasZ then zz = zzval * 1_A;
    I := ideal(0_A);
    i := 1;
    while i < #L do (
        l := L#i;
        if match("^M2BLOCK ", l) then (
            w := separate(" ", l); r := value w#2; nr := value w#3;
            B := matrix apply(nr, a -> value replace("\\[", "{", replace("\\]", "}", substring(6, L#(i+1+a)))));
            I = I + minors(r + 1, B);
            i = i + nr;
        ) else if finalMode and match("^M2TWO ", l) then (
            w := separate(" ", l); nr := value w#3;
            B := matrix apply(nr, a -> value replace("\\[", "{", replace("\\]", "}", substring(6, L#(i+1+a)))));
            I = I + minors(2, B);
            i = i + nr;
        ) else if match("^M2ZERO ", l) then (
            z := value replace("\\[", "{", replace("\\]", "}", substring(7, l)));
            I = I + ideal apply(z, k -> v_(m + k));
        );
        i = i + 1;
    );
    S := kk[vS_(m+1)..vS_n];
    toS := map(S, A, toList(m:S0*1_S) | apply(nc, k -> S_k));
    (S, toS I)
);

units = if hasZ then select(toList(1..N-1), k -> gcd(k, N) == 1) else {1};
phi = #units;
isp = q -> q > 1 and all(toList(2..floor sqrt q), d -> q % d != 0);
-- for even N prefer p = 1 mod N but NOT 1 mod 2N: then sqrt(zeta_N) is not in F_p, so a K-prime that
-- only splits over K(sqrt zeta) stays prime mod p (else it looks like a pair of twins)
goodP = q -> isp q and (q - 1) % N == 0 and (odd N or ((q - 1) // N) % 2 == 1);
nextGoodP = q -> (q = q + 1; while not goodP q do q = q + 1; q);

monicGB = P -> sort(apply(flatten entries gens gb P, g -> g * (1 / leadCoefficient g)), g -> first exponents leadMonomial g);
termsTable = (G, tag) -> flatten apply(#G, j -> apply(terms G#j, t -> ({tag, j, first exponents t}, lift(leadCoefficient t, ZZ))));

-- decompose at one root; returns list of (key, HashTable label -> value in ZZ)
decompAt = (p, wv) -> (
    -- v5: the mod-p components come from the node tree (node_driver.py): treeDir/p<p>_r<k>.primes
    kexp := first select(units, k -> (firstRoot#p)^k % p == wv);
    Sp := (ZZ/p)[(getSymbol "v")_(m+1)..(getSymbol "v")_n]; use Sp;
    tf := treeDir | "/p" | toString p | "_r" | toString kexp | ".primes";
    Ps := {}; cur := null;
    for l in lines get tf do (
        if l == "PRIME" then (if cur =!= null then Ps = append(Ps, ideal(cur | {0_Sp})); cur = {})
        else if match("^PG ", l) then cur = append(cur, value substring(3, l)));
    if cur =!= null then Ps = append(Ps, ideal(cur | {0_Sp}));
    cvp := gens Sp;
    Gs := apply(Ps, monicGB);
    ks := apply(#Ps, i -> toString (codim Ps#i, degree Ps#i, apply(Gs#i, g -> first exponents leadMonomial g),
        select(toList(0..nc-1), k -> cvp#k % Ps#i == 0)));
    apply(unique ks, ky -> (
        grp := select(toList(0..#Ps-1), i -> ks#i == ky);
        if #grp == 1 then (ky | " x1", hashTable termsTable(Gs#(grp#0), "c")) else (
            kq := #grp;
            tabs := apply(grp, i -> hashTable termsTable(Gs#i, "c"));
            labs := sort unique flatten apply(tabs, keys);
            val := (h, lb) -> if h#?lb then h#lb else 0;
            sepL := select(1, labs, lb -> #unique apply(tabs, h -> val(h, lb) % p) == kq);
            if #sepL == 0 then error "twins not separated by any coefficient";
            sep := sepL#0;
            al := apply(tabs, h -> val(h, sep) * 1_(ZZ/p));
            T := (ZZ/p)[getSymbol "T"];
            ch := product apply(al, a -> T_0 - a);
            ent := apply(kq, t -> ({"e", t}, lift(coefficient(T_0^t, ch), ZZ)));
            ent = ent | flatten apply(labs, lb -> apply(kq, t ->
                ({"s", t, lb}, lift(sum apply(kq, j -> al#j^t * val(tabs#j, lb)), ZZ))));
            (ky | " sep " | toString sep | " x" | toString kq, hashTable ent))))
);

-- per prime: all roots, consistency check, Vandermonde -> label -> {a_0..a_(phi-1)} mod p
runPrime = p -> (
    wv := if hasZ then (
        T := (ZZ/p)[getSymbol "zz"]; use T; cycT := value cycStr;
        first select(toList(1..p-1), a -> sub(cycT, {T_0 => a*1_T}) == 0)) else 1;
    firstRoot#p = wv;
    rootsK := apply(units, k -> (wv^k) % p);
    tp := cpuTime();
    D := apply(rootsK, r -> decompAt(p, r));
    keysets := apply(D, d -> sort apply(d, first));
    ok := all(keysets, ks -> ks == keysets#0);
    stderr << "PRIME " << p << " roots " << #rootsK << " classes " << toString apply(D, length)
        << (if ok then " consistent" else " INCONSISTENT") << " (" << (cpuTime() - tp) << " s cpu)" << endl;
    if not ok then return null;
    V := matrix apply(rootsK, r -> apply(phi, i -> (r^i % p) * 1_(ZZ/p)));
    Vinv := inverse V;
    res := new MutableHashTable;
    for ky in keysets#0 do (
        dat := apply(D, d -> (first select(d, x -> x#0 == ky))#1);
        labs := unique flatten apply(dat, keys);
        res#ky = hashTable apply(labs, lb -> (
            vals := transpose matrix {apply(dat, h -> (if h#?lb then h#lb else 0) * 1_(ZZ/p))};
            a := Vinv * vals;
            (lb, apply(phi, i -> lift(a_(i,0), ZZ)))));
    );
    (keysets#0, res, wv)
);

crt2 = (a, b, m1, m2) -> (
    u := (gcdCoefficients(m1, m2))#1;
    (a + m1 * (((b - a) * u) % m2)) % (m1 * m2)
);
ratrec = (x, M) -> (
    b := floor sqrt(M // 2);
    r0 := M; r1 := x % M; t0 := 0; t1 := 1;
    while r1 > b do (q := r0 // r1; (r0, r1) = (r1, r0 - q*r1); (t0, t1) = (t1, t0 - q*t1));
    if abs t1 > b or t1 == 0 then return null;
    if gcd(r1, t1) != 1 then return null;
    r1 / t1
);

-- main loop over primes
pIdx = 0; p = primeList#0;
refKeys = null; refN = 0; firstP = null;
recon = null; prevRecon = null; Mod = 1; acc = null; nPrimes = 0; tries = 0; usedPrimes = {};
nOf = ks -> sum apply(ks, k -> value last separate(" x", k));
while nPrimes < maxPrimes and tries < 4 * maxPrimes do (
    tries = tries + 1;
    rp := runPrime p;
    if rp =!= null then (
        nComp := nOf rp#0;
        if refKeys =!= null and rp#0 != refKeys and nComp < refN then (
            stderr << "  prime " << p << " has fewer components (" << nComp << " < " << refN << "): new reference" << endl;
            refKeys = null; acc = null; prevRecon = null; recon = null; Mod = 1; nPrimes = 0; usedPrimes = {});
        if refKeys === null then (refKeys = rp#0; refN = nComp; firstP = p);
        if rp#0 != refKeys then stderr << "  prime " << p << " has a different component set: skipped" << endl
        else (
            nPrimes = nPrimes + 1; usedPrimes = append(usedPrimes, p);
            res := rp#1;
            if acc === null then (
                acc = new MutableHashTable;
                for ky in refKeys do acc#ky = new MutableHashTable from apply(keys res#ky, lb -> (lb, res#ky#lb));
                Mod = p)
            else (
                for ky in refKeys do (
                    A := acc#ky; h := res#ky;
                    scan(unique(keys h | keys A), lb -> (
                        new0 := if h#?lb then h#lb else toList(phi:0);
                        old0 := if A#?lb then A#lb else toList(phi:0);
                        A#lb = apply(phi, i -> crt2(old0#i, new0#i, Mod, p)))));
                Mod = Mod * p);
            recon = new MutableHashTable; good := true;
            for ky in refKeys do recon#ky = hashTable apply(keys acc#ky, lb -> (
                rr := apply((acc#ky)#lb, x -> ratrec(x, Mod)); if any(rr, x -> x === null) then good = false; (lb, rr)));
            stable := good and prevRecon =!= null and all(refKeys, ky -> recon#ky === prevRecon#ky);
            stderr << "  CRT " << nPrimes << " primes (" << floor(log(2, Mod)) << " bits): "
                << (if not good then "no reconstruction yet" else if stable then "STABLE" else "reconstructed") << " " << stamp() << endl;
            if stable then break;
            prevRecon = if good then recon else null;
        );
    );
    pIdx = pIdx + 1; if pIdx >= #primeList then break; p = primeList#pIdx;
);
if prevRecon === null or recon === null then error "interpolation did not stabilise";

-- exact work over K = Q(zeta_N)
Kpoly = QQ[getSymbol "zz"]; use Kpoly;
K = if hasZ then toField(Kpoly / ideal(value cycStr)) else QQ;
zK = if hasZ then K_0 else 1_K;
(SK, IK) = buildI(K, zK);
cK = gens SK;
toK = lst -> sum apply(phi, i -> lst#i * zK^i);
mono = e -> product apply(nc, k -> cK#k ^ (e#k));
-- ===== v5x: extension fields =====
cycloIn = (M0, x) -> (f := x^M0 - 1; scan(select(toList(1..M0-1), d -> M0 % d == 0), d -> f = f // cycloIn(d, x)); f);
eulerPhiN = n -> #select(toList(1..n), k -> gcd(k, n) == 1);
extFields = new MutableHashTable;   -- M -> (LP, cycL, Lf, SL, IL)
extField = M0 -> (
    if not extFields#?M0 then (
        LP := QQ[getSymbol "zz"]; cycL := cycloIn(M0, LP_0); Lf := toField(LP / ideal cycL);
        (SL, IL) := buildI(Lf, (Lf_0)^(M0 // N));
        extFields#M0 = (LP, cycL, Lf, SL, IL));
    extFields#M0);
KtoL = (x, Lf, r) -> if not hasZ then x * 1_Lf else
    sum(apply(listForm lift(x, Kpoly), t -> t#1 * (Lf_0)^(r * t#0#0))) + 0_Lf;
LtoK = (y, LP, r) -> (lf := listForm lift(y, LP);
    if any(lf, t -> t#0#0 % r != 0) then null else sum(apply(lf, t -> t#1 * zK^(t#0#0 // r))) + 0_K);
denQQ = c -> if hasZ then lcm append(apply(listForm lift(c, Kpoly), t -> denominator t#1), 1) else denominator c;
cycKpoly = if hasZ then (use Kpoly; value cycStr) else null;
-- ch (in K[T]) at prime q, root zz = a: does it split into distinct linear factors?
splitsAt = (ch, q, a) -> (
    Fq := ZZ/q; Tq := Fq[getSymbol "T"];
    redc := c -> if hasZ then sum(apply(listForm lift(c, Kpoly), t -> (numerator t#1) * 1_Fq / ((denominator t#1) * 1_Fq) * (a * 1_Fq)^(t#0#0))) + 0_Fq
        else (numerator c) * 1_Fq / ((denominator c) * 1_Fq);
    f := sum(apply(listForm ch, t -> redc(t#1) * Tq_0^(t#0#0)));
    all(toList factor f, x -> first degree x#0 <= 1 and (first degree x#0 == 0 or x#1 == 1)));
primRootMod = q -> if hasZ then first select(toList(2..q-1), a -> lift(sub(cycKpoly, {Kpoly_0 => a * 1_(ZZ/q)}), ZZ) == 0) else 1;
predictR = ch -> (
    dens := lcm apply(flatten entries last coefficients ch, denQQ);
    qs := {}; q := 1;
    while #qs < 80 do (q = q + N; if isp q and dens % q != 0 then qs = append(qs, q));
    sp := apply(qs, q -> (a := primRootMod q; all(units, k -> splitsAt(ch, q, a^k % q))));
    cands0 := sort apply(select(toList(2..60), r -> eulerPhiN(N * r) > phi), r -> (eulerPhiN(N * r), r));
    good := select(cands0, pr -> (M0 := N * pr#1; sel := select(toList(0..#qs-1), i -> (qs#i - 1) % M0 == 0);
        #sel >= 3 and all(sel, i -> sp#i)));
    stderr << "    split pattern: " << #select(sp, x -> x) << "/" << #qs << " primes q = 1 mod " << N << " split ch completely";
    if #good == 0 then (stderr << "; no cyclotomic prediction" << endl; null)
    else (stderr << "; predicted M = " << N * (good#0#1) << endl; good#0#1));
-- number of irreducible factors of ch over Q(zeta_(N r)) (and the factors)
factorsOver = (ch, r) -> (
    (LP, cycL, Lf, SL, IL) := extField(N * r);
    TL := Lf[getSymbol "T"];
    chL := sum(apply(listForm ch, t -> KtoL(t#1, Lf, r) * TL_0^(t#0#0)));
    select(toList factor chL, f -> first degree f#0 > 0));
allLinear = (fs, kq) -> #fs == kq and all(fs, f -> first degree f#0 == 1 and f#1 == 1);
findR = (ch, kq) -> (
    fs0 := select(toList factor ch, f -> first degree f#0 > 0);
    cur := 1; curCount := #fs0;
    pr := predictR ch;
    for stp from 1 to 5 do (
        moved := false;
        tryR := rr -> (fsR := factorsOver(ch, rr);
            stderr << "    step " << stp << ": Q(zeta_" << N * rr << ") -> " << #fsR << " factors (currently " << curCount << ")" << endl;
            if #fsR > curCount then (cur = rr; curCount = #fsR; moved = true);
            allLinear(fsR, kq));
        if pr =!= null and pr % cur == 0 and pr != cur then (if tryR pr then return cur);
        if not moved then for mult in {2, 3, 4} do (
            if eulerPhiN(N * cur * mult) > eulerPhiN(N * cur) then (
                if tryR(cur * mult) then return cur;
                if moved then break));
        if not moved then return null);
    null);
extPieces = {};   -- (P over SL, M, r, orbit id, key)
extOrbits = {};   -- (key, M, orbit id, size, K-factor string)
extTwins = (ky, kq, h, ch, fsK) -> (
    r := findR(ch, kq);
    if r === null then return false;
    M0 := N * r;
    (LP, cycL, Lf, SL, IL) := extField M0;
    TL := Lf[getSymbol "T"];
    chL := sum(apply(listForm ch, t -> KtoL(t#1, Lf, r) * TL_0^(t#0#0)));
    fsL := select(toList factor chL, f -> first degree f#0 > 0);
    al := apply(fsL, f -> -(coefficient(1_TL, f#0)) / (coefficient(TL_0, f#0)));
    Va := matrix apply(kq, t -> apply(kq, j -> al#j ^ t));
    Vai := inverse Va;
    lbs := unique apply(select(keys h, lb -> lb#0 == "s"), lb -> lb#2);
    members := apply(kq, j -> new MutableHashTable);
    scan(lbs, lb -> (
        sv := transpose matrix {apply(kq, t -> KtoL(toK(h#{"s", t, lb}), Lf, r))};
        bv := Vai * sv;
        scan(kq, j -> (members#j)#lb = bv_(j,0))));
    -- orbit of alpha_j: the K-factor of ch it is a root of
    fKL := apply(fsK, f -> sum(apply(listForm f#0, t -> KtoL(t#1, Lf, r) * TL_0^(t#0#0))));
    orb := apply(kq, j -> first select(toList(0..#fsK-1), i -> sub(fKL#i, {TL_0 => al#j}) == 0));
    nK := 0; nL := 0;
    scan(kq, j -> (
        hm := members#j;
        np := 1 + max apply(keys hm, lb -> lb#1);
        if first degree (fsK#(orb#j))#0 == 1 then (
            G := apply(np, jj -> sum apply(select(keys hm, lb -> lb#1 == jj), lb -> (
                cK0 := LtoK(hm#lb, LP, r); if cK0 === null then error "K-member with a coefficient outside K"; cK0 * mono(lb#2))));
            cands = append(cands, (ideal G, "twinK", ky)); nK = nK + 1)
        else (
            cL := gens SL;
            G := apply(np, jj -> sum apply(select(keys hm, lb -> lb#1 == jj), lb -> hm#lb * product apply(nc, k -> cL#k ^ ((lb#2)#k))));
            extPieces = append(extPieces, (ideal G, M0, r, orb#j, ky)); nL = nL + 1)));
    scan(unique orb, o -> if first degree (fsK#o)#0 > 1 then
        extOrbits = append(extOrbits, (ky, M0, o, #select(orb, x -> x == o), toString (fsK#o)#0)));
    stderr << "  twins " << kq << " split over Q(zeta_" << M0 << "): " << nK << " members over K, " << nL << " in "
        << #unique select(orb, o -> first degree (fsK#o)#0 > 1) << " Galois orbit(s) over L" << endl;
    true);
-- =====
cands = {}; unresolved = {};
for ky in refKeys do (
    h := recon#ky;
    if match(" x1$", ky) then (
        np := 1 + max apply(keys h, lb -> lb#1);
        G := apply(np, j -> sum apply(select(keys h, lb -> lb#1 == j), lb -> toK(h#lb) * mono(lb#2)));
        cands = append(cands, (ideal G, "single", ky))
    ) else (
        kq := value last separate(" x", ky);
        e := apply(kq, t -> toK(h#{"e", t}));
        TK := K[getSymbol "T"];
        ch := TK_0^kq + sum apply(kq, t -> (e#t) * TK_0^t);
        fs := select(toList factor ch, f -> first degree f#0 > 0);
        -- interp5u: a twin class whose alpha-polynomial does not split over K is a Galois orbit of mod-p
        -- components, i.e. K-irreducible components that are not geometrically irreducible; interp5 errors,
        -- interp5u SKIPS the class (reported as UNRESOLVED, counted in the DONE line)
        if not all(fs, f -> first degree f#0 == 1 and f#1 == 1) or #fs != kq then (
            stderr << "  twins " << kq << " do not split over K: " << toString ch << endl;
            if not extTwins(ky, kq, h, ch, fs) then (
                unresolved = append(unresolved, (ky, kq, toString ch));
                stderr << "  UNRESOLVED twins " << kq << " (key " << ky << "): no cyclotomic splitting field found" << endl);
            continue);
        al := apply(fs, f -> -(coefficient(1_TK, f#0)) / (coefficient(TK_0, f#0)));
        Va := matrix apply(kq, t -> apply(kq, j -> al#j ^ t));
        Vai := inverse Va;
        lbs := unique apply(select(keys h, lb -> lb#0 == "s"), lb -> lb#2);
        members := apply(kq, j -> new MutableHashTable);
        scan(lbs, lb -> (
            sv := transpose matrix {apply(kq, t -> toK(h#{"s", t, lb}))};
            bv := Vai * sv;
            scan(kq, j -> (members#j)#lb = bv_(j,0))));
        scan(kq, j -> (
            hm := members#j;
            np := 1 + max apply(keys hm, lb -> lb#1);
            G := apply(np, jj -> sum apply(select(keys hm, lb -> lb#1 == jj), lb -> hm#lb * mono(lb#2)));
            cands = append(cands, (ideal G, "twin", ky))));
        stderr << "  twins " << kq << " split over K" << endl;
    );
);
stderr << "CANDIDATES " << #cands << " " << stamp() << endl;

-- (a) GB over K, homogeneous, contains I
tv = cpuTime();
scan(#cands, i -> (
    (P, kind, ky) := cands#i;
    lt0 := sort apply(first entries gens P, g -> first exponents leadMonomial g);
    lt1 := sort apply(first entries gens gb P, g -> first exponents leadMonomial g);
    if lt0 != lt1 then error("candidate " | toString i | " is not a Groebner basis over K");
    if not isHomogeneous P then error("candidate " | toString i | " not homogeneous");
    if not isSubset(IK, P) then error("candidate " | toString i | " does not contain I");
));
stderr << "VERIFY GB over K, homogeneous, contains I: ok (" << (cpuTime() - tv) << " s cpu)" << endl;
-- (b) primality
tv = cpuTime();
coeffDens = g -> flatten apply(flatten entries last coefficients g, c ->
    if hasZ then apply(flatten entries last coefficients lift(c, Kpoly), d -> denominator lift(d, QQ)) else {denominator c});
scan(#cands, i -> (
    (P, kind, ky) := cands#i;
    -- twins too: the alpha_j are distinct mod the prime (separating coefficient), so the
    -- alpha-Vandermonde solve commutes with reduction and member j reduces to the j-th mod-p prime
    if any(flatten apply(first entries gens P, coeffDens), d -> d % firstP == 0) then
        error("candidate " | toString i | ": denominator divisible by p")));
stderr << "VERIFY prime (reduction lemma at p = " << firstP << "): ok (" << (cpuTime() - tv) << " s cpu)" << endl;
-- (a') + (b') for the extension-field pieces
tv = cpuTime();
treeRings = new MutableHashTable;
treePrimes = new MutableHashTable;   -- (q, rootExp) -> list of monic GBs of the tree primes over ZZ/q
scan(#extPieces, i -> (
    (P, M0, r, o, ky) := extPieces#i;
    (LP, cycL, Lf, SL, IL) := extField M0;
    lt0 := sort apply(first entries gens P, g -> first exponents leadMonomial g);
    lt1 := sort apply(first entries gens gb P, g -> first exponents leadMonomial g);
    if lt0 != lt1 then error("ext piece " | toString i | " is not a Groebner basis over L");
    if not isHomogeneous P then error("ext piece " | toString i | " not homogeneous");
    if not isSubset(IL, P) then error("ext piece " | toString i | " does not contain I");
    -- explicit reduction at a degree-1 prime of L over a tree prime q = 1 mod M0
    qs := select(usedPrimes, q -> (q - 1) % M0 == 0);
    if #qs == 0 then error("ext piece " | toString i | ": no tree prime = 1 mod " | toString M0);
    q := qs#0; Fq := ZZ/q; wK := firstRoot#q;
    wM := first select(toList(2..q-1), a -> (lift(sub(cycL, {LP_0 => a * 1_Fq}), ZZ) == 0) and ((a * 1_Fq)^r == wK * 1_Fq));
    if not treeRings#?q then treeRings#q = Fq[(getSymbol "v")_(m+1)..(getSymbol "v")_n];
    Sq := treeRings#q;
    redL := c -> sum(apply(listForm lift(c, LP), t -> (
        if (denominator t#1) % q == 0 then error("ext piece " | toString i | ": denominator divisible by " | toString q);
        (numerator t#1) * 1_Fq / ((denominator t#1) * 1_Fq) * (wM * 1_Fq)^(t#0#0)))) + 0_Fq;
    Gq := apply(first entries gens P, g -> sum(apply(listForm g, t -> redL(t#1) * product apply(nc, k -> Sq_k ^ ((t#0)#k)))));
    Gq = sort(apply(Gq, g -> g * (1 / leadCoefficient g)), g -> first exponents leadMonomial g);
    if not treePrimes#?q then (
        use Sq; Ps0 := {}; cur := null;
        for l in lines get(treeDir | "/p" | toString q | "_r1.primes") do (
            if l == "PRIME" then (if cur =!= null then Ps0 = append(Ps0, ideal(cur | {0_Sq})); cur = {})
            else if match("^PG ", l) then cur = append(cur, value substring(3, l)));
        if cur =!= null then Ps0 = append(Ps0, ideal(cur | {0_Sq}));
        treePrimes#q = apply(Ps0, monicGB));
    if not any(treePrimes#q, G0 -> #G0 == #Gq and all(toList(0..#Gq-1), j -> G0#j == Gq#j)) then
        error("ext piece " | toString i | ": reduction mod " | toString q | " is not the GB of a tree prime");
));
if #extPieces > 0 then (stderr << "VERIFY ext pieces: GB over L, homogeneous, contains I; prime by explicit reduction to a tree prime: ok ("
    << #extPieces << " pieces, " << (cpuTime() - tv) << " s cpu)" << endl);
-- (c) covering certificate: SKIPPED in interp5u
stderr << "VERIFY certificate: SKIPPED (uncertified completeness) " << stamp() << endl;
Ps = apply(cands, first);
minimal = select(Ps, P -> not any(Ps, Q -> Q != P and isSubset(Q, P)));
-- output in the m2b format: generators over K print with zz, variables v_k
f = openOut outfile;
for P in minimal do (
    f << "PRIME" << endl;
    if hasZ then f << "PG " << cycStr << endl;      -- m2b format: primes of QQ[zz, c] containing Phi_N
    for g in first entries gens P do f << "PG " << toString g << endl;
);
f << "DONE " << #minimal << " " << #cands << " UNCERTIFIED_COVER unresolved_twin_classes " << #unresolved << " (" << sum(apply(unresolved, u -> u#1)) << " mod-p comps) ext_pieces " << #extPieces << " " << (if finalMode then "FINAL " else "") << "interp " << toString usedPrimes << " wall " << (currentTime() - w0) << endl;
close f;
-- extension-field pieces: per M, a primes file over Q(zeta_M) and the mat with N = M (for m2b_import_m2.m2)
scan(unique apply(extPieces, x -> x#1), M0 -> (
    (LP, cycL, Lf, SL, IL) := extField M0; r := M0 // N;
    pf := openOut(outfile | ".extM" | toString M0 | ".primes");
    sel := select(extPieces, x -> x#1 == M0);
    for x in sel do (
        pf << "PRIME" << endl << "PG " << toString cycL << endl;
        for g in first entries gens x#0 do pf << "PG " << toString g << endl);
    pf << "DONE " << #sel << " ext pieces over Q(zeta_" << M0 << ") r=" << r << " UNCERTIFIED_COVER" << endl; close pf;
    mf := openOut(outfile | ".extM" | toString M0 | ".mat");
    scan(#L, i -> (l := L#i;
        mf << (if i == 0 then (w := separate(" ", l); demark(" ", {w#0, w#1, w#2, toString M0} | drop(w, 4)))
            else if match("^CYC ", l) then "CYC " | toString cycL
            else replace("zz", "(zz^" | toString r | ")", l)) << endl));
    close mf));
if #extPieces > 0 then (
    ef := openOut(outfile | ".ext");
    for o in extOrbits do ef << "ORBIT key " << o#0 << " M " << o#1 << " Kfactor " << o#2 << " size " << o#3 << " poly " << o#4 << endl;
    k := 0;
    for x in extPieces do (k = k + 1; ef << "PIECE " << k << " M " << x#1 << " Kfactor " << x#3 << " key " << x#4 << endl);
    close ef);
