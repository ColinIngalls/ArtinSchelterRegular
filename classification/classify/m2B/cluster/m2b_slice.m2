-- Probabilistic mod-p probe of a stage-B combo ideal by random linear slices (witness points).
-- I (step-1 M2BLOCK minors + M2ZERO, + two-generator 2x2 minors unless "nofinal") over ZZ/p, zz = w^k.
-- I is c-homogeneous: work projectively in the random affine chart  sum a_i c_i = 1  and add d random
-- linear forms.  dim(I + chart + L_d) = 0 and nonempty  <=>  V(I) has (affine cone) dimension >= d+1 there;
-- for d = the top dimension the points are witness points of the top-dimensional components.
-- Optional: saturate by a random element f of a known-family ideal (Rabinowitsch t f - 1) to drop
-- witness points on known families (file of generators in the c's, one per line, 0-based c_0..c_{nc-1}).
-- gauge mode ("gauge"): instead of the projective chart, fix the torus gauge as in m2b_node.m2 torus mode
-- (grading lattice W of I, unimodular gauge set S, c_S = 1) and cut by d random AFFINE hyperplanes: one point per
-- torus orbit instead of deg(orbit) points.  Only components with c_S != 0 are seen (use several seeds/gauges).
-- usage: M2 --script m2b_slice.m2 <mat> <S0|-> <p> <rootExp> <dlist comma> <seed> <out> [nofinal] [gauge] [known=FILE] [stop]  (stop: after the first nonempty slice -- dlist descending)
args = drop(commandLine, 3);
matfile = args#0; eta0 = args#1 != "-"; S0 = if eta0 then value args#1 else 1;
p = value args#2; rootExp = value args#3; dl = apply(separate(",", args#4), value);
seed = value args#5; outfile = args#6;
finalMode = not member("nofinal", args);
kn = select(args, a -> match("^known=", a)); knownFile = if #kn > 0 then substring(6, kn#0) else null;
setRandomSeed seed;
L = lines get matfile;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3;
n = m + nc; hasZ = N > 2;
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
tS = getSymbol "tsat";
R = kp[vS_(m+1)..vS_n, tS];
I = (map(R, A, toList(m:S0*1_R) | apply(nc, k -> R_k))) I;
cv = take(gens R, nc); tv = R_nc;
I = ideal select(first entries gens I, g -> g != 0);
fsat = null;
if knownFile =!= null then (
    use R; c = cv;
    KJ = apply(select(lines get knownFile, l -> #l > 0), l -> value l);
    fsat = sum(KJ, g -> random(kp) * g);
);
rnd = () -> sum(cv, x -> random(kp) * x);
gaugeMode = member("gauge", args);
chart = {rnd() - 1};
if gaugeMode then (
    G0 := first entries gens I;
    rows := {};
    scan(G0, g -> (ex := apply(exponents g, e -> take(e, nc)); if #ex > 1 then scan(drop(ex, 1), e -> rows = append(rows, e - ex#0))));
    W := transpose gens ker (if #rows == 0 then map(ZZ^0, ZZ^nc, 0) else matrix rows);
    rk := numrows W;
    -- random order of the coordinates so that different seeds try different gauges
    perm := random toList(0..nc-1);
    Sg := null;
    for s in subsets(perm, rk) do if Sg === null and abs det submatrix(W, s) == 1 then Sg = s;
    if Sg === null then error "no unimodular gauge";
    chart = apply(Sg, k -> cv#k - 1);
    stderr << "gauge rank " << rk << " S = " << toString Sg << endl;
);
rnd1 = () -> if gaugeMode then rnd() - random(kp) else rnd();
o = openOut outfile;
o << "SLICE " << matfile << " p=" << p << " k=" << rootExp << " seed=" << seed << " final=" << finalMode << " ngens=" << numgens I << " known=" << toString knownFile << " gauge=" << gaugeMode << endl;
stopFirst = member("stop", args); found = false;
scan(dl, d -> if not found then (
    t0 := cpuTime(); w0 := currentTime();
    Ld := ideal(chart | apply(d, j -> rnd1()));
    J := I + Ld + ideal(if fsat =!= null then tv * fsat - 1 else tv);
    G := gb J;
    dm := dim J; dg := if dm == 0 then degree J else -1;
    o << "D " << d << " dim " << dm << " degree " << dg << " gbsize " << numcols gens G << " cpu " << (cpuTime() - t0) << " wall " << (currentTime() - w0) << endl;
    if stopFirst and dm >= 0 then found = true;
    if dm == 0 and dg > 0 then (
        Ps := minimalPrimes J;
        o << "  points " << #Ps << " residue degrees " << toString sort apply(Ps, P -> degree P) << " (" << (cpuTime() - t0) << " s)" << endl;
    );
    o << flush;
));
o << "DONE" << endl; close o;
