-- m2B step 2 from the MATRIX form (m2b_mat_tail.m): builds the combo ideal in M2 as
--   sum_i minors(r_i + 1, B_i) + (coordinates forced to 0) + cyclotomic relation,
-- then exactly as m2b_primes.m2 (s variable: saturate by s) or m2b_primes_eta0.m2 (S0 given: s = S0).
-- usage: M2 --script m2b_primes_mat.m2 <matfile> <outfile> [S0]     (S0 => torsion-point mode)
args = drop(commandLine, 3);
matfile = args#0; outfile = args#1;
eta0 = #args > 2; S0 = if eta0 then value args#2 else 1;
L = lines get matfile;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3;
n = m + nc;
if N > 2 then R = QQ[zz, v_1..v_n] else R = QQ[v_1..v_n];
use R;
cycl = select(L, l -> match("^CYC ", l));
cyc = if N > 2 then ideal(value substring(4, cycl#0)) else ideal(0_R);
I = cyc;
i = 1;
while i < #L do (
    l = L#i;
    if match("^M2BLOCK ", l) then (
        w = separate(" ", l); r = value w#2; nr = value w#3;
        B = matrix apply(nr, a -> value replace("\\[", "{", replace("\\]", "}", substring(6, L#(i+1+a)))));
        I = I + minors(r + 1, B);
        i = i + nr;
    ) else if match("^M2ZERO ", l) then (
        z = value replace("\\[", "{", replace("\\]", "}", substring(7, l)));
        I = I + ideal apply(z, k -> v_(m + k));
    );
    i = i + 1;
);
t0 = cpuTime();
if eta0 then (
    S = if N > 2 then QQ[zz, v_(m+1)..v_n] else QQ[v_(m+1)..v_n];
    o = if N > 2 then 1 else 0;
    toS = map(S, R, (if N > 2 then {S_0} else {}) | toList(m:S0*1_S) | apply(nc, k -> S_(o+k)));
    P = minimalPrimes toS I;
) else (
    if m > 0 then I = saturate(I, product apply(m, j -> v_(j+1)));
    P = minimalPrimes I;
);
t1 = cpuTime();
f = openOut outfile;
for p in P do (
    f << "PRIME" << endl;
    for g in first entries gens p do f << "PG " << toString g << endl;
);
f << "DONE " << #P << " " << #P << " " << (t1 - t0) << endl;
close f;
