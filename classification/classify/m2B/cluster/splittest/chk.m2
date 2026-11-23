L = lines get "mats/st090_c2211.mat";
R = QQ[v_1..v_15]; use R;
I = ideal(0_R); i = 1;
while i < #L do ( l = L#i;
  if match("^M2BLOCK ", l) then ( w = separate(" ", l); r = value w#2; nr = value w#3;
     B = matrix apply(nr, a -> value replace("\\[", "{", replace("\\]", "}", substring(6, L#(i+1+a)))));
     I = I + minors(r+1, B); i = i + nr; )
  else if match("^M2ZERO ", l) then ( z = value replace("\\[", "{", replace("\\]", "}", substring(7, l))); I = I + ideal apply(z, k -> v_(1+k)); );
  i = i + 1; );
I = sub(I, v_1 => 1);
rd = file -> ( Ps := {}; cur := null; for l in lines get file do ( if l == "PRIME" then (if cur =!= null then Ps = append(Ps, cur); cur = {}) else if match("^PG ", l) then cur = append(cur, value substring(3, l))); Ps = append(Ps, cur); apply(Ps, g -> ideal(g | {0_R})));
A = rd "primes/st090_c2211.eta0.primes"; Bs = rd "splittest/st090_c2211.primes";
print("A contains I: " | toString apply(A, P -> isSubset(I, P)));
print("B contains I: " | toString apply(Bs, P -> isSubset(I, P)));
print("A4 subset B1: " | toString isSubset(A#4, Bs#1) | "  A1 subset B3: " | toString isSubset(A#1, Bs#3));
print("A prime: " | toString apply({A#1, A#4}, P -> isPrime P));
