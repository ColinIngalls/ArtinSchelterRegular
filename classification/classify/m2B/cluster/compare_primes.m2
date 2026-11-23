-- compare two stage-B step-1 primes files (PRIME / PG lines) for the same combo.
-- usage: M2 --script compare_primes.m2 <matfile> <fileA> <fileB>
-- prints SAME if the two lists of primes are equal as sets, else the unmatched ones.
args = drop(commandLine, 3);
L = lines get args#0;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3; n = m + nc;
R = if N > 2 then QQ[zz, v_1..v_n] else QQ[v_1..v_n];
use R;
readP = file -> (
    Ps := {}; cur := null;
    for l in lines get file do (
        if l == "PRIME" then (if cur =!= null then Ps = append(Ps, cur); cur = {})
        else if match("^PG ", l) then cur = append(cur, value substring(3, l)));
    if cur =!= null then Ps = append(Ps, cur);
    apply(Ps, g -> ideal(g | {0_R})));
A = readP args#1; B = readP args#2;
ua = select(toList(0..#A-1), a -> not any(B, Q -> Q == A#a));
ub = select(toList(0..#B-1), b -> not any(A, Q -> Q == B#b));
if #ua == 0 and #ub == 0 then print("SAME " | toString(#A)) else print("DIFF A " | toString(#A) | " B " | toString(#B) | " onlyA " | toString ua | " onlyB " | toString ub);
