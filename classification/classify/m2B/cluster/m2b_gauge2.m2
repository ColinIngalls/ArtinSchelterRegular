-- Torus part of a stage-B combo ideal by GAUGE FIXING (exact over QQ[zz]).
-- I is homogeneous for the grading lattice W (r x nc integer weights on the c-coordinates, zz has
-- weight 0): G = (G_m)^r acts on V(I) by c_k -> t^{w_k} c_k.  Choose gauge coordinates S, |S| = r,
-- with W_S unimodular: then on the torus T = {all c_k != 0}, V(I) cap T = G x Slice,
-- Slice = V(I) cap T cap {c_S = 1}, via y_k = c_k * prod_{j in S} c_j^{a_kj}, a_k = -W_S^-1 w_k.
-- So the torus components of V(I) correspond 1-1 to the components of the slice (over QQ[zz]).
-- Lift: substitute y_k -> c_k * c_S^{a_k} into the slice prime's generators, clear denominators,
-- saturate by prod c.  Each lifted P is checked to contain I.
--
-- usage: M2 --script m2b_gauge.m2 <matfile> <outfile> [S0|-]
-- output: PRIME/PG/DONE file of the torus components (primes containing no c_k).
args = drop(commandLine, 3);
matfile = args#0; outfile = args#1;
eta0 = #args > 2 and args#2 != "-"; S0 = if eta0 then value args#2 else 1;
satMode = if #args > 3 then args#3 else "prod";   -- prod | seq | nosat
L = lines get matfile;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3;
n = m + nc;
w0 = currentTime();
stamp = () -> toString(currentTime() - w0) | " s wall";

vS = getSymbol "v"; zS = getSymbol "zz";
A = if N > 2 then QQ[zS, vS_1..vS_n] else QQ[vS_1..vS_n];
use A;
I = if N > 2 then ideal(value substring(4, (select(L, l -> match("^CYC ", l)))#0)) else ideal(0_A);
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
o = if N > 2 then 1 else 0;
R = if N > 2 then QQ[zS, vS_(m+1)..vS_n] else QQ[vS_(m+1)..vS_n];
toR = map(R, A, (if N > 2 then {R_0} else {}) | toList(m:S0*1_R) | apply(nc, k -> R_(o+k)));
I = toR I;
use R;
cv = apply(nc, k -> R_(o + k));
cycI = if N > 2 then ideal(value substring(4, (select(L, l -> match("^CYC ", l)))#0)) else ideal(0_R);

-- grading lattice: w with every generator w-homogeneous (exponent differences orthogonal to w)
rows = {};
scan(first entries gens I, g -> (
    ex := apply(exponents g, e -> drop(e, o));       -- drop the zz exponent
    if #ex > 1 then scan(drop(ex, 1), e -> rows = append(rows, e - ex#0));
));
D = if #rows == 0 then map(ZZ^0, ZZ^nc, 0) else matrix rows;
K = gens ker D;                                      -- nc x r
rk = numcols K;
W = transpose K;                                     -- r x nc
stderr << "GRADING rank " << rk << " (nc " << nc << ", " << #rows << " difference rows)" << endl;
stderr << "W = " << toString entries W << endl;

-- gauge coordinates: unimodular r x r column subset
Sg = null;
for s in subsets(toList(0..nc-1), rk) do (
    if Sg === null and abs det submatrix(W, s) == 1 then Sg = s;
);
if Sg === null then error "no unimodular gauge (finite stabiliser): not handled yet";
WS = submatrix(W, Sg);
WSinv = inverse(WS ** QQ);
stderr << "GAUGE S = " << toString Sg << endl;
nonS = toList(set(0..nc-1) - set Sg);

-- slice
t0 = cpuTime();
Jsl = I + ideal(apply(Sg, k -> cv#k - 1));
if satMode == "prod" then Jsl = saturate(Jsl, product apply(nonS, k -> cv#k)) else if satMode == "seq" then scan(nonS, k -> (Jsl = saturate(Jsl, cv#k); stderr << "  sat c" << k << " " << (cpuTime() - t0) << " s" << endl));
stderr << "SLICE ideal (" << satMode << ", " << (cpuTime() - t0) << " s cpu), codim " << codim Jsl << endl;
t1 = cpuTime();
Qs = if Jsl == ideal(1_R) then {} else minimalPrimes Jsl;
if satMode == "nosat" then Qs = select(Qs, Q -> all(nonS, k -> cv#k % Q != 0));
stderr << "SLICE primes " << #Qs << " (" << (cpuTime() - t1) << " s cpu) " << stamp() << endl;

-- lift
FR = frac R;
yimg = apply(nc, k -> if member(k, Sg) then 1_FR else (
    a := -(WSinv * (submatrix(W, {k}) ** QQ));  -- r x 1, should be integral
    e := apply(rk, j -> (q := a_(j,0); if denominator q != 1 then error "non-integral exponent"; numerator q));
    (cv#k)_FR * product apply(rk, j -> (cv#(Sg#j))_FR ^ (e#j))));
yimgList = (if N > 2 then {(R_0)_FR} else {}) | yimg;
sub2 = map(FR, R, yimgList);
allc = product cv;
lifted = apply(Qs, Q -> (
    tl := cpuTime();
    nums := apply(first entries gens Q, f -> numerator sub2 f);
    -- (c_S, y) -> c is an isomorphism G_m^S x A^nonS -> {c_S != 0}: saturating by the gauge coordinates suffices
    P := ideal(nums) + cycI; scan(Sg, j -> P = saturate(P, cv#j));
    ok := isSubset(I, P);
    stderr << "LIFT slice prime -> codim " << codim P << " containsI " << toString ok << " (" << (cpuTime() - tl) << " s cpu)" << endl;
    if not ok then error "lifted prime does not contain I";
    P));
f = openOut outfile;
for p in lifted do (
    f << "PRIME" << endl;
    for g in first entries gens p do f << "PG " << toString g << endl;
);
f << "DONE " << #lifted << " " << #Qs << " gauge " << toString Sg << " wall " << (currentTime() - w0) << endl;
close f;
stderr << "DONE " << stamp() << endl;
