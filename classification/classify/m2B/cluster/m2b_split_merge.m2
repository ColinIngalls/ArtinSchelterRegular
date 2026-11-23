-- merge the part files of m2b_split.m2 (K M mode): union, dedup, keep the inclusion-minimal primes.
-- usage: M2 --script m2b_split_merge.m2 <matfile> <outfile> <part files...>
-- (part files are in the same ring as the m2b_split output: QQ[zz, v_(m+1)..v_n] or QQ[v_(m+1)..v_n])
args = drop(commandLine, 3);
L = lines get args#0;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3; n = m + nc;
R = if N > 2 then QQ[zz, v_(m+1)..v_n] else QQ[v_(m+1)..v_n];
use R;
found = {}; ok = true;
for pf in drop(args, 2) do (
    cur := null; done := false;
    for l in lines get pf do (
        if l == "PRIME" then (if cur =!= null then found = append(found, ideal(cur | {0_R})); cur = {})
        else if match("^PG ", l) then cur = append(cur, value substring(3, l))
        else if match("^DONE ", l) then done = true;
    );
    if cur =!= null then found = append(found, ideal(cur | {0_R}));
    if not done then (ok = false; stderr << "INCOMPLETE part " << pf << endl);
);
if not ok then error "some part files are incomplete";
dedupL = {}; scan(found, P -> if not any(dedupL, Q -> Q == P) then dedupL = append(dedupL, P)); found = dedupL;
minimal = select(found, P -> not any(found, Q -> Q != P and isSubset(Q, P)));
f = openOut args#1;
for p in minimal do ( f << "PRIME" << endl; for g in first entries gens p do f << "PG " << toString g << endl; );
f << "DONE " << #minimal << " " << #found << " merged " << #args - 2 << " parts" << endl;
close f;
