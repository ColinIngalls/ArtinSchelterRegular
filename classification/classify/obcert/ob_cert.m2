-- ob_cert.m2 IN OUT: exact second-order obstruction certificate (Prop 9.1.1) at the point q of IN (make_input.py).
-- Independent of the Magma pipeline: everything is recomputed from the six relations over K = Q(z), z = zeta_10.
-- D_3 near q: rank S3 <= 44, S3 = 48 x 64 matrix with rows r_i (x) x_c, x_a (x) r_i.  A k[t]/t^3-point through q
-- with velocity phi1 is r_i + t phi1_i + t^2 phi2_i together with lifts sigma_s + t sigma1_s + t^2 sigma2_s of a basis
-- sigma_s of the left kernel of S3 (free of rank 4 over k[t]/t^3 iff the 45-minors vanish), with
--   order 1:  sigma1_s S3 + sigma_s S3(phi1) = 0,    order 2:  sigma2_s S3 + sigma1_s S3(phi1) + sigma_s S3(phi2) = 0.
-- This is the linear system A x = b in x = (phi2, sigma1, sigma2).  Certificate of inconsistency: y with y A = 0, y b != 0.
args = drop(commandLine, 1 + position(commandLine, a -> match("ob_cert", a)));
inFile = args#0; outFile = args#1;
control = #args > 2 and args#2 == "control";   -- positive control: no dimension asserts, expect SOLVABLE
R0 = QQ[z]; K = toField(R0 / ideal(z^4 - z^3 + z^2 - z + 1)); z = sub(z, K);
value get inFile;
r = matrix(K, apply(relRows, row -> apply(row, e -> sub(e, K))));       -- 6 x 16, column 4(a-1)+(b-1) <-> x_a x_b
pr = s -> (stderr << s << endl);
-- column basis of the span of M (gens ker over a field need not be minimal)
colBasis = M -> (c := {}; rk := 0;
    for j to numcols M - 1 do (r2 := rank M_(append(c, j)); if r2 > rk then (c = append(c, j); rk = r2));
    M_c);
assert(rank r == 6);
w2 = (a, b) -> 4*a + b;  w3 = (a, b, c) -> 16*a + 4*b + c;              -- 0-based letters
S3of = phi -> (  -- phi: 6 x 16; rows (i,c): phi_i (x) x_c, then rows (i,a): x_a (x) phi_i
    M := mutableMatrix(K, 48, 64);
    for i to 5 do for c to 3 do for a to 3 do for b to 3 do M_(4*i + c, w3(a, b, c)) = phi_(i, w2(a, b));
    for i to 5 do for a to 3 do for b to 3 do for c to 3 do M_(24 + 4*i + a, w3(a, b, c)) = phi_(i, w2(b, c));
    matrix M);
S3 = S3of r;
rk = rank S3; pr("rank S3 = " | rk); assert(rk == 44);
sig = transpose colBasis gens ker transpose S3;      -- 4 x 48, sig * S3 = 0
assert(numrows sig == 4 and sig * S3 == 0 and rank sig == 4);
L3 = colBasis gens ker S3;                            -- 64 x 20, S3 * L3 = 0
-- tangent space: phi (96 = 6 x 16 coordinates) with sig_s S3(phi) L3 = 0
unit = k -> matrix(K, apply(6, i -> apply(16, j -> if 16*i + j == k then 1 else 0)));
vecOf = phi -> transpose matrix {flatten entries phi};                -- 96 x 1
condOf = phi -> transpose matrix {flatten entries (sig * S3of(phi) * L3)};
Cond = fold((A, B) -> A | B, apply(96, k -> condOf unit k));           -- 80 x 96
Zt = colBasis gens ker Cond;
HomRR = fold((A, B) -> A | B, flatten apply(6, i -> apply(6, j ->
    vecOf matrix(K, apply(6, k -> if k == i then flatten entries r^{j} else toList(16:0_K))))));
Bv = fold((A, B) -> A | B, flatten apply(4, p -> apply(4, q -> (      -- delta: x_q -> x_p as a derivation
    phi := mutableMatrix(K, 6, 16);
    for i to 5 do for a to 3 do for b to 3 do (cf := r_(i, w2(a, b));
        if cf != 0 then (if a == q then phi_(i, w2(p, b)) = phi_(i, w2(p, b)) + cf;
                          if b == q then phi_(i, w2(a, p)) = phi_(i, w2(a, p)) + cf));
    vecOf matrix phi))));
rH = rank HomRR; dimZ = numcols Zt - rH; dimB = rank(HomRR | Bv) - rH;
pr("dim Z = " | dimZ | ", dim B (orbit) = " | dimB | ", dim Hom(R,R) = " | rH);
if not control then assert(dimZ == 16 and dimB == 15);
-- phi1: first basis vector of Zt outside Hom + B
j = position(toList(0..numcols Zt - 1), k -> rank(HomRR | Bv | Zt_{k}) > rH + dimB);
phi1v = Zt_{j};
phi1 = matrix(K, apply(6, i -> apply(16, c -> phi1v_(16*i + c, 0))));
P1 = S3of phi1;
-- order-2 system A x = b; unknowns: phi2 (96), sigma1_s (4 x 48), sigma2_s (4 x 48); equations (order, s, column)
nU = 96 + 384; nE = 512;
A = mutableMatrix(K, nE, nU); b = mutableMatrix(K, nE, 1);
for s to 3 do (
    sP1 := sig^{s} * P1;
    for col to 63 do (
        e1 := 64*s + col; e2 := 256 + 64*s + col;
        b_(e1, 0) = - sP1_(0, col);
        for row to 47 do (A_(e1, 96 + 48*s + row) = S3_(row, col);         -- sigma1_s S3
                          A_(e2, 96 + 48*s + row) = P1_(row, col);         -- sigma1_s S3(phi1)
                          A_(e2, 288 + 48*s + row) = S3_(row, col))));     -- sigma2_s S3
for k to 95 do (M := sig * S3of(unit k);                                   -- sigma_s S3(phi2)
    for s to 3 do for col to 63 do A_(256 + 64*s + col, k) = M_(s, col));
A = matrix A; b = matrix b;
-- order 1 alone (rows 0..255, unknowns sigma1): solvable, witness sigma1
A1 = A^{0..255}_{96..287}; b1 = b^{0..255};
sol1 = b1 // A1; assert(A1 * sol1 == b1);
rA = rank A; rAb = rank(A | b); pr("order-2 system: rank A = " | rA | ", rank [A|b] = " | rAb);
if control then (pr("CONTROL " | familyName | ": " | (if rAb == rA then "SOLVABLE (unobstructed), as expected" else "OBSTRUCTED -- control FAILED")); exit 0);
assert(rAb == rA + 1);
Y = transpose colBasis gens ker transpose A;          -- rows y with y A = 0
yi = position(toList(0..numrows Y - 1), i -> (Y^{i} * b) != 0);
y = Y^{yi}; assert(y * A == 0 and (y * b)_(0, 0) != 0);
-- write the certificate (M2 syntax, elements of K as polynomials in z)
str = M -> toString entries M;
(outFile << "-- obstruction certificate " << familyName << " (ob_cert.m2); K = Q(z), z^4 - z^3 + z^2 - z + 1 = 0" << endl
  << "familyName = \"" << familyName << "\";" << endl << "pointVals = " << toString pointVals << ";" << endl
  << "relRows = " << str r << ";" << endl
  << "sigmaRows = " << str sig << ";" << endl
  << "phi1Rows = " << str phi1 << ";" << endl
  << "sigma1Rows = " << str matrix pack(48, flatten entries sol1) << ";" << endl
  << "yRow = " << str y << ";" << endl
  << "dims = {44, 16, 15, 36};  -- rank S3, dim Z, dim orbit, dim Hom(R,R)" << endl << close);
pr("CERTIFICATE " | familyName | ": OBSTRUCTED_ORDER2, written to " | outFile);
