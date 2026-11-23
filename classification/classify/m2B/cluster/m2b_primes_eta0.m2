-- m2B step 2, torsion-point variant (paper, Corollary 5.4 / twist homogeneity): minimal primes
-- of the combo ideal at the torsion point eta0 of the branch, i.e. with every s-variable set
-- to 1 (or to S0), over QQ (zeta_N as zz with its cyclotomic relation when N > 2). No s variables remain.
-- The import step (m2b_import_eta0_tail.m) twists each prime back to the generic fibre.
-- usage: M2 --script m2b_primes_eta0.m2 <gensfile> <outfile>
args = drop(commandLine, 3);
gensfile = args#0; outfile = args#1;
-- optional base point s0 (any point of the branch works by twist homogeneity; default 1 = eta0)
S0 = if #args > 2 then value args#2 else 1;
L = lines get gensfile;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3;
n = m + nc;
if N > 2 then R = QQ[zz, v_1..v_n] else R = QQ[v_1..v_n];
use R;
cycl = select(L, l -> match("^CYC ", l));
cyc = if N > 2 then ideal(value substring(4, cycl#0)) else ideal(0_R);
I = ideal apply(select(drop(L, 1), l -> not match("^CYC ", l)), l -> value l) + cyc;
-- the ring without the s-variables (names v_{m+1}..v_n kept, so the import parses unchanged)
S = if N > 2 then QQ[zz, v_(m+1)..v_n] else QQ[v_(m+1)..v_n];
o = if N > 2 then 1 else 0;
toS = map(S, R, (if N > 2 then {S_0} else {}) | toList(m:S0*1_S) | apply(nc, k -> S_(o+k)));
I0 = toS I;
t0 = cpuTime();
P = minimalPrimes I0;
t1 = cpuTime();
f = openOut outfile;
for p in P do (
    f << "PRIME" << endl;
    for g in first entries gens p do f << "PG " << toString g << endl;
);
f << "DONE " << #P << " " << #P << " " << (t1 - t0) << endl;
close f;
