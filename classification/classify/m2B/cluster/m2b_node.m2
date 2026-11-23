-- One node of the mod-p coordinate/torus decomposition tree (driver: node_driver.py).
-- Ideal: I (+ the two-generator 2x2 minors = FINAL mode) over ZZ/p with zz = w^k (w = first root of
-- Phi_N mod p, k = rootExp), at the node (Z, F):  J = (I + c_Z) : (prod c_F)^inf.
--   mode "direct": minimalPrimes J.
--   mode "torus" : components of J with every c_k, k notin Z, nonzero, by gauge fixing: grading
--                  lattice W of J (exponent differences of its generators, coordinates notin Z),
--                  unimodular gauge S, slice primes of J + (c_S - 1) not containing any c_k (k notin
--                  Z), lifted back by y_k = c_k * prod_{j in S} c_j^{a_kj} (numerators, saturate by
--                  the gauge coordinates; on {c_S != 0} this is an isomorphism with G_m^S x slice).
-- Every node prime contains I; the components of V(I) are the minimal ones over all nodes, when the
-- nodes form a tree of splits (torus part + ordered boundary children, see node_driver.py).
-- usage: M2 --script m2b_node.m2 <matfile> <S0|-> <p> <rootExp> <Z,comma|-> <F,comma|-> <mode> <outfile> [nofinal]
allowableThreads = 1;   -- one thread per node job (the driver runs many in parallel)
args = drop(commandLine, 3);
matfile = args#0;
eta0 = args#1 != "-"; S0 = if eta0 then value args#1 else 1;
p = value args#2; rootExp = value args#3;
parseL = s -> if s == "-" then {} else apply(separate(",", s), value);
Z = parseL args#4; F = parseL args#5; mode = args#6; outfile = args#7;
finalMode = not (#args > 8 and args#8 == "nofinal");   -- nofinal: step-1 ideal; step 2 in m2b_assemble2.m2
L = lines get matfile;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3;
n = m + nc; hasZ = N > 2;
t0 = cpuTime();
kp = ZZ/p;
wv = if hasZ then (
    cycStr = substring(4, (select(L, l -> match("^CYC ", l)))#0);
    T = kp[getSymbol "zz"]; use T; cycT = value cycStr;
    (first select(toList(1..p-1), a -> sub(cycT, {T_0 => a*1_T}) == 0))^rootExp % p) else 1;
vS = getSymbol "v";
A = kp[vS_1..vS_n]; use A;
if hasZ then zz = wv * 1_A;
I = ideal(0_A);
i = 1;
while i < #L do (
    l = L#i;
    if match("^M2BLOCK ", l) then (
        w = separate(" ", l); r = value w#2; nr = value w#3;
        B = matrix apply(nr, a -> value replace("\\[", "{", replace("\\]", "}", substring(6, L#(i+1+a)))));
        I = I + minors(r + 1, B); i = i + nr;
    ) else if finalMode and match("^M2TWO ", l) then (
        w = separate(" ", l); nr = value w#3;
        B = matrix apply(nr, a -> value replace("\\[", "{", replace("\\]", "}", substring(6, L#(i+1+a)))));
        I = I + minors(2, B); i = i + nr;
    ) else if match("^M2ZERO ", l) then (
        z = value replace("\\[", "{", replace("\\]", "}", substring(7, l)));
        I = I + ideal apply(z, k -> v_(m + k));
    );
    i = i + 1;
);
R = kp[vS_(m+1)..vS_n];
I = (map(R, A, toList(m:S0*1_R) | apply(nc, k -> R_k))) I;
cv = gens R;
J = I + ideal(apply(Z, k -> cv#k) | {0_R});
if #F > 0 then J = saturate(J, product apply(F, k -> cv#k));
Ps = {};
(
if J == ideal(1_R) then Ps = {}
else if mode == "direct" then Ps = minimalPrimes J
else if mode == "torus" then (
    free = toList(set(0..nc-1) - set Z);
    -- grading lattice of J on the free coordinates
    G = select(first entries gens gb J, g -> g != 0);
    rows = {};
    scan(G, g -> (ex := apply(exponents g, e -> e_free); if #ex > 1 then scan(drop(ex, 1), e -> rows = append(rows, e - ex#0))));
    W = transpose gens ker (if #rows == 0 then map(ZZ^0, ZZ^#free, 0) else matrix rows);
    rk = numrows W;
    Sg = null;   -- positions in free
    for s in subsets(toList(0..#free-1), rk) do if Sg === null and abs det submatrix(W, s) == 1 then Sg = s;
    if Sg === null then error "no unimodular gauge";
    gauge = apply(Sg, j -> free#j);
    nonG = toList(set free - set gauge);
    Q = minimalPrimes(J + ideal(apply(gauge, k -> cv#k - 1) | {0_R}));
    Q = select(Q, q -> all(nonG, k -> cv#k % q != 0));
    WSinv = inverse(submatrix(W, Sg) ** QQ);
    FR = frac R;
    yimg = apply(nc, k -> if member(k, gauge) or member(k, Z) then (if member(k, Z) then 0_FR else 1_FR) else (
        a := -(WSinv * (submatrix(W, {position(free, x -> x == k)}) ** QQ));
        e := apply(rk, j -> (q := a_(j,0); if denominator q != 1 then error "non-integral exponent"; numerator q));
        (cv#k)_FR * product apply(rk, j -> (cv#(gauge#j))_FR ^ (e#j))));
    sub2 = map(FR, R, yimg);
    Ps = apply(Q, q -> (
        P := ideal(apply(first entries gens q, f -> numerator sub2 f) | apply(Z, k -> cv#k));
        scan(gauge, k -> P = saturate(P, cv#k));
        P));
    stderr << "TORUS gauge " << toString gauge << " grading rank " << rk << " slice primes " << #Q << endl;
) else error("unknown mode " | mode)
);
f = openOut outfile;
for P in Ps do (
    f << "PRIME" << endl;
    for g in first entries gens P do f << "PG " << toString g << endl;
);
f << "DONE " << #Ps << " " << mode << " " << (cpuTime() - t0) << endl;
close f;
