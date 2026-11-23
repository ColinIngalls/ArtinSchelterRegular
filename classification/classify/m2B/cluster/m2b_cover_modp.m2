-- MOD-p covering test, the cheap companion of step (c) of m2b_interp5.m2 (whose exact certificate over
-- K = Q(zeta_N), I : P_1^inf : ... : P_r^inf = (1), can take days, e.g. st117_c222).
-- Over ZZ/p with zz = w^rootExp (w = the smallest root of CYC mod p, as in m2b_assemble2.m2), with the FINAL
-- ideal I (block minors + M2TWO 2x2 minors + M2ZERO, as m2b_interp5 "final") and the mod-p FINAL primes of
-- the tree (treeDir/p<p>_r<rootExp>.primes = the reductions of the interpolated candidates):
--   (1) each P_i is prime of the recorded dim and contains I mod p;  dim I = max dim P_i;
--   (2) I : P_1^inf : ... : P_r^inf = (1) mod p (saturations in order of increasing codim, as the exact run).
-- What it proves: V(I_p) = union V(P_i,p) at this (p, root).  For all but finitely many primes this is
-- equivalent to the exact statement over K (a K-component missing from the candidates reduces to a
-- component of V(I_p) outside the union); it is NOT a certificate for one given p.  Running it at several
-- primes / all roots is strong evidence.
-- usage: M2 --script m2b_cover_modp.m2 <matfile> <treeDir> <p> <rootExp> [S0|-]
args = drop(commandLine, 3);
L = lines get args#0; treeDir = args#1; p = value args#2; rootExp = value args#3;
eta0 = #args > 4 and args#4 != "-"; S0 = if eta0 then value args#4 else 1;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3; n = m + nc; hasZ = N > 2;
if m > 0 and not eta0 then error "svar mode with an s variable not supported: give S0";
w0 = currentTime();
stamp = () -> toString(currentTime() - w0) | " s wall";
kp = ZZ/p;
wv = if hasZ then (
    cycStr = substring(4, (select(L, l -> match("^CYC ", l)))#0);
    T = kp[getSymbol "zz"]; use T; cycT = value cycStr;
    (first select(toList(1..p-1), a -> sub(cycT, {T_0 => a*1_T}) == 0))^rootExp % p) else 1;
A = kp[(getSymbol "v")_1..(getSymbol "v")_n]; use A;
if hasZ then zz = wv * 1_A;
I = ideal(0_A);
i = 1;
while i < #L do (
    l = L#i;
    if match("^M2BLOCK ", l) then (
        w = separate(" ", l); r = value w#2; nr = value w#3;
        B = matrix apply(nr, a -> value replace("\\[", "{", replace("\\]", "}", substring(6, L#(i+1+a)))));
        I = I + minors(r + 1, B); i = i + nr;
    ) else if match("^M2TWO ", l) then (
        w = separate(" ", l); nr = value w#3;
        B = matrix apply(nr, a -> value replace("\\[", "{", replace("\\]", "}", substring(6, L#(i+1+a)))));
        I = I + minors(2, B); i = i + nr;
    ) else if match("^M2ZERO ", l) then (
        z = value replace("\\[", "{", replace("\\]", "}", substring(7, l)));
        I = I + ideal apply(z, k -> v_(m + k));
    );
    i = i + 1;
);
R = kp[(getSymbol "v")_(m+1)..(getSymbol "v")_n];
I = (map(R, A, toList(m:S0*1_R) | apply(nc, k -> R_k))) I;
use R;
tf = treeDir | "/p" | toString p | "_r" | toString rootExp | ".primes";
Ps = {}; cur = null;
for l in lines get tf do (
    if l == "PRIME" then (if cur =!= null then Ps = append(Ps, ideal(cur | {0_R})); cur = {})
    else if match("^PG ", l) then cur = append(cur, value substring(3, l)));
if cur =!= null then Ps = append(Ps, ideal(cur | {0_R}));
stderr << "COVERMODP " << tf << " p=" << p << " root=" << rootExp << " zz=" << wv << " primes=" << #Ps << " I: " << numgens I << " gens" << endl;
-- (1) containment, dims
dI = dim I;
dP = apply(Ps, P -> dim P);
stderr << "  dim I = " << dI << "; dims of the P_i: " << toString tally dP << " (" << stamp() << ")" << endl;
if dI != max dP then error "dim I != max dim P_i: a top-dimensional component is missing";
scan(#Ps, j -> if not isSubset(I, Ps#j) then error("P_" | toString j | " does not contain I"));
stderr << "  every P_i contains I (" << stamp() << ")" << endl;
-- (2) saturation chain
J = I;
ord = sort(toList(0..#Ps-1), j -> codim Ps#j);
scan(ord, j -> if J != ideal(1_R) then (
    tl := cpuTime(); J = saturate(J, Ps#j);
    stderr << "  SAT " << j << " (dim " << dP#j << "): " << (if J == ideal(1_R) then "UNIT" else
        toString numgens J | " gens, dim " | toString dim J) << " (" << (cpuTime() - tl) << " s cpu, " << stamp() << ")" << endl));
(if J == ideal(1_R) then
    stderr << "COVERMODP OK p=" << p << " root=" << rootExp << ": V(I) = union of the " << #Ps << " primes mod p (" << stamp() << ")" << endl
else (
    stderr << "COVERMODP FAILED p=" << p << " root=" << rootExp << ": residual dim " << dim J << ", degree " << degree J << endl;
    stderr << "  residual gens: " << toString first entries gens J << endl;
));
