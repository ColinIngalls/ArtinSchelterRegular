-- compare two primes files over ZZ/p. usage: M2 --script compare_modp.m2 <matfile> <p> <A> <B>
args = drop(commandLine, 3);
L = lines get args#0; p = value args#1;
hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; n = m + nc;
R = (ZZ/p)[(getSymbol "v")_(m+1)..(getSymbol "v")_n]; use R;
readP = file -> ( Ps := {}; cur := null; for l in lines get file do ( if l == "PRIME" then (if cur =!= null then Ps = append(Ps, cur); cur = {}) else if match("^PG ", l) then cur = append(cur, value substring(3, l))); if cur =!= null then Ps = append(Ps, cur); apply(Ps, g -> ideal(g | {0_R})));
A = readP args#2; B = readP args#3;
ua = select(toList(0..#A-1), a -> not any(B, Q -> Q == A#a)); ub = select(toList(0..#B-1), b -> not any(A, Q -> Q == B#b));
if #ua == 0 and #ub == 0 then print("SAME " | toString(#A)) else print("DIFF A " | toString(#A) | " B " | toString(#B) | " onlyA " | toString ua | " onlyB " | toString ub);
