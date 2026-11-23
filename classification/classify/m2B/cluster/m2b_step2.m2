-- m2B step 2 in M2: add the two-generator-lemma 2x2 minors (M2TWO blocks of the matrix file) to each
-- step-1 prime and decompose again, so the Magma import no longer needs a RadicalDecomposition.
--   svar mode (no S0): primes in QQ[zz, s, c]; P + J is saturated by s again.
--   eta0 mode (S0 given): primes in QQ[zz, c] (s = S0), as written by m2b_primes_eta0.m2 / _mat.m2.
-- The union over P of minimalPrimes(P + J) covers V(I + J) for I = intersection of the P; we keep the
-- minimal ones (= the components of V(I + J)). Output: same PRIME/PG/DONE format.
-- usage: M2 --script m2b_step2.m2 <matfile> <step-1 primes> <outfile> [S0]
args = drop(commandLine, 3);
matfile = args#0; primesfile = args#1; outfile = args#2;
eta0 = #args > 3; S0 = if eta0 then value args#3 else 1;
L = lines get matfile;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3;
n = m + nc;
if N > 2 then R = QQ[zz, v_1..v_n] else R = QQ[v_1..v_n];
use R;
cycl = select(L, l -> match("^CYC ", l));
cyc = if N > 2 then ideal(value substring(4, cycl#0)) else ideal(0_R);
J = ideal(0_R);
i = 1;
while i < #L do (
    l = L#i;
    if match("^M2TWO ", l) then (
        w = separate(" ", l); nr = value w#3;
        B = matrix apply(nr, a -> value replace("\\[", "{", replace("\\]", "}", substring(6, L#(i+1+a)))));
        J = J + minors(2, B);
        i = i + nr;
    );
    i = i + 1;
);
-- the ring the step-1 primes live in
if eta0 then (
    S = if N > 2 then QQ[zz, v_(m+1)..v_n] else QQ[v_(m+1)..v_n];
    o = if N > 2 then 1 else 0;
    toS = map(S, R, (if N > 2 then {S_0} else {}) | toList(m:S0*1_S) | apply(nc, k -> S_(o+k)));
    J = toS J; cyc = toS cyc;
    use S;
) else S = R;
-- read the step-1 primes (names v_k, zz match the ring S)
P1 = {}; cur = {};
for l in lines get primesfile do (
    if l == "PRIME" then ( if #cur > 0 then P1 = append(P1, cur); cur = {}; )
    else if match("^PG ", l) then cur = append(cur, value substring(3, l));
);
if #cur > 0 then P1 = append(P1, cur);
t0 = cpuTime();
Q = {};
for g in P1 do (
    K = ideal(g) + J + cyc;
    if not eta0 and m > 0 then K = saturate(K, product apply(m, j -> S_((if N > 2 then 1 else 0) + j)));
    if K != ideal(1_S) then Q = Q | minimalPrimes K;
);
-- minimal elements: drop Q_a if it contains some other Q_b (ties: keep the first copy)
keep = {};
for a from 0 to #Q - 1 do (
    if not any(#Q, b -> b != a and isSubset(Q#b, Q#a) and (Q#a != Q#b or b < a)) then keep = append(keep, Q#a);
);
t1 = cpuTime();
f = openOut outfile;
for p in keep do (
    f << "PRIME" << endl;
    for g in first entries gens p do f << "PG " << toString g << endl;
);
f << "DONE " << #keep << " " << #Q << " " << (t1 - t0) << " step2 from " << #P1 << endl;
close f;
