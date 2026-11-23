-- final1122 item 3: exact generic-point tests on the prime ideal itself.  A = QQ[c, z]/(Q + Phi_N(z)) = K[c]/Q (a
-- domain); ranks over Frac(A) via M2's rank (= rank of the module over the domain A).  Lower bounds are confirmed
-- by a random compression det(X M Y) that is nonzero in A.
J = scriptCommandLine#1;
load (J | ".data.m2");
cyc = n -> (x := local x; R0 := QQ[x]; f := x^n - 1; for d from 1 to n-1 do if n % d == 0 then f = f // gcd(f, x^d - 1); sub(f, {x => z}));
S = QQ[c_1..c_NC, z, MonomialOrder => {GRevLex => NC, GRevLex => 1}];
I = ideal value GENSSTR + ideal cyc NN;
A = S / I;
zA = sub(z, A); cA = i -> sub(c_i, A);
Mg = mutableMatrix(A, 16, 16);
for t in ENT do Mg_(t#0 - 1, t#1 - 1) = Mg_(t#0 - 1, t#1 - 1) + cA(t#2) * zA^(sum(4, i -> EE#i * (t#3)#i));
Mg = matrix Mg;
pr = s -> (stdio << s << endl << flush);
pr(J | " rank Mg over Frac(A) = " | toString rank Mg);
-- independent rows: 6 random combinations of the 16 rows
setRandomSeed 7;
R6 = random(A^6, A^16) * Mg;
pr(J | " rank R6 = " | toString rank R6);
-- two-generator test for every pair
for pq in subsets(4, 2) do (
  U := apply(pq, i -> i);
  outside := select(16, j -> not (member(j // 4, U) and member(j % 4, U)));
  r := rank submatrix(R6, outside);
  pr(J | " pair " | toString(apply(U, i -> i+1)) | ": relations confined to U(x)U = " | toString(6 - r)));
-- dim A_3 at the generic point: I_3 = R(x)V + V(x)R
rows3 = flatten apply(6, i -> flatten apply(4, x -> (
   v1 := new MutableList from 64:0_A; v2 := new MutableList from 64:0_A;
   for j from 0 to 15 do (a := j // 4; b := j % 4;
      v1#(16*a + 4*b + x) = v1#(16*a + 4*b + x) + R6_(i, j);     -- r (x) x
      v2#(16*x + 4*a + b) = v2#(16*x + 4*a + b) + R6_(i, j));    -- x (x) r
   {toList v1, toList v2})));
M3 = matrix rows3;
r3 = rank M3;
pr(J | " generic dim A_3 = " | toString(64 - r3) | " (expected 20)");
