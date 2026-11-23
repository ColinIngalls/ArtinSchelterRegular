-- Probabilistic mod-p dimension probe of a stage-B combo by random linear slices, KERNEL formulation (for blocks
-- whose (r+1)-minors cannot be written down, e.g. st134-136: one 16x16 block of rank 6 = C(16,7)^2 minors).
-- Block B (nr x n) of exact rank r (the combo fixes the exact rank):
--   rank <= r :  B * Q * [I_k ; Y] = 0  (Q random n x n, k = n - r, Y = r x k new variables; generic chart of the
--               kernel Grassmannian, misses only a proper closed subset of each component)
--   rank >= r :  (P_B * B * Q_B) * Z_B = I_r  (random r x nr P, n x r Q; Z = r x r new variables, i.e. the random
--               r x r minor is invertible -- a determinant in 60-70 variables would have ~10^8 terms)
-- so the incidence variety is birational to V(I) /\ {exact ranks} and has the same dimension.
-- + M2TWO 2x2 minors (unless nofinal), M2ZERO; chart sum a_i c_i = 1 + d random linear forms in the c's.
-- dim 0 & nonempty <=> V has affine-cone dimension >= d+1 at a generic point of some component (top dim = largest
-- such d + 1).  Optional known=FILE (polys in c_0..c_{nc-1}, one per line): Rabinowitsch  tknown * f - 1 with
-- f a random combination, removes the components contained in V(FILE).
-- usage: M2 --script m2b_slice_kernel.m2 <mat> <S0|-> <p> <rootExp> <dlist comma> <seed> <out> [nofinal] [nosat] [known=FILE] [primes]
args = drop(commandLine, 3);
matfile = args#0; eta0 = args#1 != "-"; S0 = if eta0 then value args#1 else 1;
p = value args#2; rootExp = value args#3; dl = apply(separate(",", args#4), value);
seed = value args#5; outfile = args#6;
finalMode = not member("nofinal", args); rankSat = not member("nosat", args); doPrimes = member("primes", args);
kn = select(args, a -> match("^known=", a)); knownFile = if #kn > 0 then substring(6, kn#0) else null;
setRandomSeed seed;
L = lines get matfile;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3;
n = m + nc; hasZ = N > 2;
kp = ZZ/p;
wv = if hasZ then (
    cycStr = substring(4, (select(L, l -> match("^CYC ", l)))#0);
    T = kp[getSymbol "zz"]; use T; cycT = value cycStr;
    (first select(toList(1..p-1), a -> sub(cycT, {T_0 => a*1_T}) == 0))^rootExp % p) else if N == 2 then p - 1 else 1;
vS = getSymbol "v";
A = kp[vS_1..vS_n]; use A;
if N > 1 then zz = wv * 1_A;
blocks = {}; twos = {}; zeros = {};
i = 1;
while i < #L do (
    l = L#i;
    if match("^M2BLOCK ", l) then (
        w = separate(" ", l); r = value w#2; nr = value w#3;
        B = matrix apply(nr, a -> value replace("\\[", "{", replace("\\]", "}", substring(6, L#(i+1+a)))));
        blocks = append(blocks, (r, B)); i = i + nr;
    ) else if finalMode and match("^M2TWO ", l) then (
        w = separate(" ", l); nr = value w#3;
        B = matrix apply(nr, a -> value replace("\\[", "{", replace("\\]", "}", substring(6, L#(i+1+a)))));
        twos = append(twos, B); i = i + nr;
    ) else if match("^M2ZERO ", l) then (
        zeros = value replace("\\[", "{", replace("\\]", "}", substring(7, l)));
    );
    i = i + 1;
);
-- kernel variables: block b has r_b x k_b variables y_(b,a,j)
kb = apply(blocks, b -> (r := b#0; nn := numcols b#1; if r >= min(numrows b#1, nn) then 0 else nn - r));
nyb = apply(#blocks, b -> blocks#b#0 * kb#b + (if kb#b > 0 and rankSat and blocks#b#0 > 0 then (blocks#b#0)^2 else 0));
off = apply(#blocks, b -> nc + sum(take(nyb, b)));
yS = getSymbol "y"; tS = getSymbol "tsat"; uS = getSymbol "tknown";
ny = sum nyb;
R = kp[vS_(m+1)..vS_n, yS_1..yS_(max(ny,1)), tS, uS];
phi = map(R, A, toList(m:S0*1_R) | apply(nc, k -> R_k));
cv = take(gens R, nc); tv = R_(numgens R - 2); uv = R_(numgens R - 1);
eqs = {}; satf = 1_R;
scan(#blocks, b -> (
    r := blocks#b#0; B := phi blocks#b#1; nn := numcols B; k := kb#b;
    if k > 0 then (
        Q := sub(random(kp^nn, kp^nn), R);
        Ymat := matrix apply(r, a -> apply(k, j -> R_(off#b + a*k + j)));
        K := (id_(R^k)) || Ymat;
        eqs = eqs | flatten entries (B * Q * K);
        if rankSat and r > 0 then (
            P := sub(random(kp^r, kp^(numrows B)), R); Q2 := sub(random(kp^nn, kp^r), R);
            Zm := matrix apply(r, a -> apply(r, j -> R_(off#b + r*k + a*r + j)));
            eqs = eqs | flatten entries (P * B * Q2 * Zm - id_(R^r)));
    )));
scan(twos, B -> eqs = eqs | flatten entries gens minors(2, phi B));
eqs = eqs | apply(zeros, k -> cv#(k-1));
I = ideal select(eqs, g -> g != 0);
fsat = null;
if knownFile =!= null then (
    c = cv;
    KJ = apply(select(lines get knownFile, l -> #l > 0), l -> value l);
    fsat = sum(KJ, g -> random(kp) * g));
rnd = () -> sum(cv, x -> random(kp) * x);
o = openOut outfile;
o << "SLICEK " << matfile << " p=" << p << " k=" << rootExp << " seed=" << seed << " final=" << finalMode << " ranksat=" << rankSat << " neqs=" << numgens I << " nvars=" << numgens R << " kernel=" << toString kb << " known=" << toString knownFile << endl << flush;
scan(dl, d -> (
    t0 := cpuTime(); w0 := currentTime();
    Ld := ideal({rnd() - 1} | apply(d, j -> rnd()));
    J := I + Ld + ideal(tv) + ideal(if fsat =!= null then uv * fsat - 1 else uv);
    G := gb J;
    dm := dim J; dg := if dm == 0 then degree J else -1;
    o << "D " << d << " dim " << dm << " degree " << dg << " gbsize " << numcols gens G << " cpu " << (cpuTime() - t0) << " wall " << (currentTime() - w0) << endl << flush;
    if doPrimes and dm == 0 and dg > 0 then (
        Ps := minimalPrimes J;
        o << "  points " << #Ps << " residue degrees " << toString sort apply(Ps, P -> degree P) << " (" << (cpuTime() - t0) << " s)" << endl << flush);
));
o << "DONE" << endl; close o;
