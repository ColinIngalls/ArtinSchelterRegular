-- m2B step 2: minimal primes of the combo ideal over QQ (zeta_N as the variable zz with its
-- cyclotomic relation when N > 2), saturated by the s-variables; keep the primes that
-- dominate the s-torus (their elimination ideal in QQ[zz, s] is just the cyclotomic one).
-- usage: M2 --script m2b_primes.m2 <gensfile> <outfile>
args = drop(commandLine, 3);
gensfile = args#0; outfile = args#1;
L = lines get gensfile;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3;
n = m + nc;
if N > 2 then R = QQ[zz, v_1..v_n] else R = QQ[v_1..v_n];
use R;
cycl = select(L, l -> match("^CYC ", l));
cyc = if N > 2 then ideal(value substring(4, cycl#0)) else ideal(0_R);
I = ideal apply(select(drop(L, 1), l -> not match("^CYC ", l)), l -> value l) + cyc;
svars = apply(m, j -> v_(j+1)); cvars = apply(nc, k -> v_(m+k+1));
t0 = cpuTime();
if m > 0 then I = saturate(I, product svars);
P = minimalPrimes I;
t1 = cpuTime();
f = openOut outfile;
cnt = 0;
-- no dominance filter here (eliminate over all c is expensive): a prime containing a nonzero
-- polynomial in s alone becomes the unit ideal over K(s) and is dropped at import
for p in P do (
    cnt = cnt + 1;
    f << "PRIME" << endl;
    for g in first entries gens p do f << "PG " << toString g << endl;
);
f << "DONE " << #P << " " << cnt << " " << (t1 - t0) << endl;
close f;
