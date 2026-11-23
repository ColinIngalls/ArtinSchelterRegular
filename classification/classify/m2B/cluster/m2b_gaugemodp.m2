-- PROBE (not exact): torus part of a stage-B combo ideal mod p via gauge fixing, plus timing of the
-- boundary pieces I + (c_k).  Tells whether the hard part of a combo is the torus or the boundary.
-- usage: M2 --script m2b_gaugemodp.m2 <matfile> [S0|-] [p|0] [boundary]
args = drop(commandLine, 3);
matfile = args#0;
eta0 = #args > 1 and args#1 != "-"; S0 = if eta0 then value args#1 else 1;
L = lines get matfile;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3;
n = m + nc; hasZ = N > 2;
isp = q -> q > 1 and all(toList(2..floor sqrt q), d -> q % d != 0);
p = if #args > 2 and args#2 != "0" then value args#2 else (q := 32003; while not (isp q and (q - 1) % N == 0) do q = q + 1; q);
doBoundary = #args > 3 and args#3 == "boundary";
cycStr = if hasZ then substring(4, (select(L, l -> match("^CYC ", l)))#0) else "";
kp = ZZ/p;
wv = if hasZ then (T = kp[getSymbol "zz"]; use T; cycT = value cycStr; first select(toList(1..p-1), a -> sub(cycT, {T_0 => a*1_T}) == 0)) else 1;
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
    ) else if match("^M2ZERO ", l) then (
        z = value replace("\\[", "{", replace("\\]", "}", substring(7, l)));
        I = I + ideal apply(z, k -> v_(m + k));
    );
    i = i + 1;
);
R = kp[vS_(m+1)..vS_n];
I = (map(R, A, toList(m:S0*1_R) | apply(nc, k -> R_k))) I;
cv = gens R;
-- grading lattice
rows = {};
scan(first entries gens I, g -> (ex := exponents g; if #ex > 1 then scan(drop(ex, 1), e -> rows = append(rows, e - ex#0))));
W = transpose gens ker (if #rows == 0 then map(ZZ^0, ZZ^nc, 0) else matrix rows);
rk = numrows W;
stderr << "p " << p << " NC " << nc << " generators " << numgens I << " GRADING rank " << rk << endl;
Sg = null;
for s in subsets(toList(0..nc-1), rk) do if Sg === null and abs det submatrix(W, s) == 1 then Sg = s;
if Sg === null then error "no unimodular gauge";
nonS = toList(set(0..nc-1) - set Sg);
stderr << "GAUGE " << toString Sg << endl;
t0 = cpuTime();
Qs = minimalPrimes(I + ideal apply(Sg, k -> cv#k - 1));
Qt = select(Qs, Q -> all(nonS, k -> cv#k % Q != 0));
stderr << "TORUS slice primes " << #Qs << ", torus " << #Qt << " codims " << toString apply(Qt, codim) << " (" << (cpuTime() - t0) << " s cpu)" << endl;
if doBoundary then scan(nc, k -> (
    tb := cpuTime();
    Pb := minimalPrimes(I + ideal(cv#k));
    stderr << "BOUNDARY c" << k << ": " << #Pb << " primes (" << (cpuTime() - tb) << " s cpu)" << endl));
stderr << "PROBE DONE" << endl;
