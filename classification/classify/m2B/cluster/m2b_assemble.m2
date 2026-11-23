-- assemble the node outputs of one (p, root) tree: union, dedup, inclusion-minimal primes over ZZ/p.
-- usage: M2 --script m2b_assemble.m2 <matfile> <p> <outfile> <node files...>
args = drop(commandLine, 3);
L = lines get args#0; p = value args#1; outfile = args#2;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; n = m + nc;
R = (ZZ/p)[(getSymbol "v")_(m+1)..(getSymbol "v")_n]; use R;
found = {}; ok = true;
for pf in drop(args, 3) do (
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
dedupL = {}; scan(found, P -> if not any(dedupL, Q -> Q == P) then dedupL = append(dedupL, P));
minimal = select(dedupL, P -> not any(dedupL, Q -> Q != P and isSubset(Q, P)));
f = openOut outfile;
for P in minimal do ( f << "PRIME" << endl; for g in first entries gens P do f << "PG " << toString g << endl; );
f << "DONE " << #minimal << " " << #dedupL << " assembled from " << #args - 3 << " nodes" << endl;
close f;
