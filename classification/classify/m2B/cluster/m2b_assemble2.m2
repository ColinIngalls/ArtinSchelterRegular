-- assemble the node outputs of one (p, root) tree computed on the STEP-1 ideal (node flag nofinal),
-- and do step 2 mod p: components of V(I + J2) (J2 = two-generator 2x2 minors, M2TWO blocks) are the
-- inclusion-minimal primes among minimalPrimes(P + J2), P over the components of V(I) -- exactly as
-- m2b_step2.m2 does over QQ[zz], here over ZZ/p with zz = w^rootExp.
-- usage: M2 --script m2b_assemble2.m2 <matfile> <p> <outfile> <S0|-> <rootExp> <node files...>
args = drop(commandLine, 3);
L = lines get args#0; p = value args#1; outfile = args#2;
eta0 = args#3 != "-"; S0 = if eta0 then value args#3 else 1; rootExp = value args#4;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3; n = m + nc; hasZ = N > 2;
kp = ZZ/p;
wv = if hasZ then (
    cycStr = substring(4, (select(L, l -> match("^CYC ", l)))#0);
    T = kp[getSymbol "zz"]; use T; cycT = value cycStr;
    (first select(toList(1..p-1), a -> sub(cycT, {T_0 => a*1_T}) == 0))^rootExp % p) else 1;
A = kp[(getSymbol "v")_1..(getSymbol "v")_n]; use A;
if hasZ then zz = wv * 1_A;
J2 = ideal(0_A);
i = 1;
while i < #L do (
    l = L#i;
    if match("^M2TWO ", l) then (
        w = separate(" ", l); nr = value w#3;
        B = matrix apply(nr, a -> value replace("\\[", "{", replace("\\]", "}", substring(6, L#(i+1+a)))));
        J2 = J2 + minors(2, B); i = i + nr;
    );
    i = i + 1;
);
R = kp[(getSymbol "v")_(m+1)..(getSymbol "v")_n];
J2 = (map(R, A, toList(m:S0*1_R) | apply(nc, k -> R_k))) J2;
use R;
found = {}; ok = true;
for pf in drop(args, 5) do (
    cur := null; done := false;
    for l in lines get pf do (
        if l == "PRIME" then (if cur =!= null then found = append(found, ideal(cur | {0_R})); cur = {})
        else if match("^PG ", l) then cur = append(cur, value substring(3, l))
        else if match("^DONE ", l) then done = true;
    );
    if cur =!= null then found = append(found, ideal(cur | {0_R}));
    if not done then (ok = false; stderr << "INCOMPLETE " << pf << endl);
);
if not ok then error "incomplete node files";
dedup = Ls -> (out := {}; scan(Ls, P -> if not any(out, Q -> Q == P) then out = append(out, P)); out);
minimalOf = Ls -> select(Ls, P -> not any(Ls, Q -> Q != P and isSubset(Q, P)));
step1 = minimalOf dedup found;
fin = {};
scan(step1, P -> (K := P + J2; if K != ideal(1_R) then fin = fin | minimalPrimes K));
fin = minimalOf dedup fin;
f = openOut outfile;
for P in fin do ( f << "PRIME" << endl; for g in first entries gens P do f << "PG " << toString g << endl; );
f << "DONE " << #fin << " " << #step1 << " step-1 comps, step 2 mod p; assembled from " << #args - 5 << " nodes" << endl;
close f;
