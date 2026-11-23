-- test: ideal built from the matrix file == ideal from the gens file (after saturating by s if m > 0)
args = drop(commandLine, 3); gensfile = args#0; matfile = args#1;
L = lines get gensfile; hdr = separate(" ", L#0); m = value hdr#1; nc = value hdr#2; N = value hdr#3; n = m + nc;
if N > 2 then R = QQ[zz, v_1..v_n] else R = QQ[v_1..v_n]; use R;
cycl = select(L, l -> match("^CYC ", l)); cyc = if N > 2 then ideal(value substring(4, cycl#0)) else ideal(0_R);
Ig = ideal apply(select(drop(L, 1), l -> not match("^CYC ", l)), l -> value l) + cyc;
M = lines get matfile; Im = cyc; i = 1;
while i < #M do ( l = M#i;
    if match("^M2BLOCK ", l) then ( w = separate(" ", l); r = value w#2; nr = value w#3;
        B = matrix apply(nr, a -> value replace("\\[", "{", replace("\\]", "}", substring(6, M#(i+1+a)))));
        Im = Im + minors(r + 1, B); i = i + nr; )
    else if match("^M2ZERO ", l) then ( z = value replace("\\[", "{", replace("\\]", "}", substring(7, l)));
        Im = Im + ideal apply(z, k -> v_(m + k)); );
    i = i + 1; );
if m > 0 then ( s = product apply(m, j -> v_(j+1)); Ig = saturate(Ig, s); Im = saturate(Im, s); );
print(gensfile | ": gens " | toString numgens Ig | ", mat-ideal equal: " | toString(Ig == Im));
