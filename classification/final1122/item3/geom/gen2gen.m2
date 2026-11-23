-- final1122 item 3: EXACT generic two-generator test on the prime ideal Q (K = Q(zeta_N), A = QQ[c,z]/(Q + Phi_N)).
-- dim(R cap U(x)U) >= 2 at the generic point  <=>  rank of the outside-U(x)U block of 6 generically independent
-- rows is <= 4  <=>  all its 5x5 minors lie in Q + (Phi_N).  Generic independence of the 6 rows: a 6x6 minor not in Q.
J = scriptCommandLine#1; U = value scriptCommandLine#2;   -- U = list of 0-based generator indices, e.g. {0,1}
load (J | ".data.m2");
cyc = n -> (x := local x; R0 := QQ[x]; f := x^n - 1; for d from 1 to n-1 do if n % d == 0 then f = f // gcd(f, x^d - 1); sub(f, {x => z}));
S = QQ[c_1..c_NC, z, MonomialOrder => {GRevLex => NC, GRevLex => 1}];
I = ideal value GENSSTR + ideal cyc NN;
G = gb I;
pr = s -> (stdio << s << endl << flush);
Mg = mutableMatrix(S, 16, 16);
for t in ENT do Mg_(t#0 - 1, t#1 - 1) = Mg_(t#0 - 1, t#1 - 1) + c_(t#2) * z^(sum(4, i -> EE#i * (t#3)#i));
Mg = matrix Mg;
-- greedy: rows whose 6x6 minors are nonzero mod Q
rowsel = null;
setRandomSeed 3;
for tr from 1 to 2000 do (
  rs := sort take(random toList(0..15), 6);
  cs := sort take(random toList(0..15), 6);
  d := det submatrix(Mg, rs, cs);
  if d % G != 0 then (rowsel = rs; pr(J | " rows " | toString rs | " independent at the generic point (minor on cols " | toString cs | " not in Q)"); break));
if rowsel === null then error "no generically independent rows found";
M6 = submatrix(Mg, rowsel, toList(0..15));
outside = select(16, j -> not (member(j // 4, U) and member(j % 4, U)));
B = submatrix(M6, outside);
t0 = cpuTime();
mins = flatten entries gens minors(5, B);
nz = select(mins, m -> m % G != 0);
pr(J | " pair " | toString(apply(U, i -> i + 1)) | ": " | toString(#mins) | " 5x5 minors, " | toString(#nz) | " not in Q  => generic confined relations " | (if #nz == 0 then ">= 2: DEAD_TWO_GENERATOR (exact)" else "<= 1") | " (" | toString(cpuTime() - t0) | "s)");
