-- usage: M2 --script m2b_known_from_primes.m2 <mat> <p> <outprefix>  (small combos only: test files for m2b_slice known=)
-- write the generators of each mod-p minimal prime of a small combo as known-family files (c_k, 0-based)
args = drop(commandLine, 3); matfile = args#0; p = value args#1; outp = args#2;
L = lines get matfile; hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3;
kp = ZZ/p; T = kp[getSymbol "zz"]; use T; cycT = value substring(4, (select(L, l -> match("^CYC ", l)))#0);
wv = first select(toList(1..p-1), a -> sub(cycT, {T_0 => a*1_T}) == 0);
A = kp[(getSymbol "v")_1..(getSymbol "v")_(m+nc)]; use A; zz = wv*1_A; I = ideal 0_A; i = 1;
while i < #L do (l := L#i;
  if match("^M2BLOCK ", l) then (w := separate(" ", l); r := value w#2; nr := value w#3;
     B := matrix apply(nr, a -> value replace("\\[", "{", replace("\\]", "}", substring(6, L#(i+1+a))))); I = I + minors(r+1, B); i = i + nr)
  else if match("^M2TWO ", l) then (w := separate(" ", l); nr := value w#3;
     B := matrix apply(nr, a -> value replace("\\[", "{", replace("\\]", "}", substring(6, L#(i+1+a))))); I = I + minors(2, B); i = i + nr)
  else if match("^M2ZERO ", l) then (z := value replace("\\[", "{", replace("\\]", "}", substring(7, l))); I = I + ideal apply(z, k -> A_(m+k-1)));
  i = i + 1);
Ps = minimalPrimes I; Cr = kp[(getSymbol "c")_0..(getSymbol "c")_(nc-1)]; toC = map(Cr, A, toList(m:1_Cr) | gens Cr);
scan(#Ps, j -> (P := Ps#j; f := openOut(outp | "." | j);
  stderr << j << " dim " << dim P << " degree " << degree P << " ngens " << numgens P << endl;
  scan(first entries gens toC P, g -> f << toString g << endl); close f));
