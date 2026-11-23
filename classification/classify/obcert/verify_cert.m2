-- verify_cert.m2 CERT: checks an obstruction certificate (written by ob_cert.m2) using only the data in CERT.
-- Exact linear algebra over K = Q(z), z^4 - z^3 + z^2 - z + 1 = 0.  Checks, for q = span of the six relations:
--  (1) rank r = 6; rank S3 = 44 (so dim A_3 = 20 and the left kernel of S3 has dimension 48 - 44 = 4);
--  (2) sigma (4 x 48): sigma S3 = 0, rank 4  => a basis of the left kernel;
--  (3) dim T_q D_3 = 16 and dim T_q(GL4 q) = 15 (both modulo Hom(R,R), of dimension 36);
--  (4) phi1 is tangent (witness sigma1: sigma1 S3 + sigma S3(phi1) = 0) and not tangent to the orbit;
--  (5) the order-2 system A x = b in x = (phi2, sigma1, sigma2) is inconsistent: y A = 0 and y b != 0.
-- Matrix conventions: column 4(a-1)+(b-1) of a relation row <-> x_a x_b; S3 rows (i,c) = r_i (x) x_c (i = 1..6,
-- c = 1..4), then (i,a) = x_a (x) r_i; S3 columns 16(a-1)+4(b-1)+(c-1) <-> x_a x_b x_c.  Unknowns of A: phi2 (96 =
-- 6 x 16, row-major), sigma1_s (s = 1..4, 48 each), sigma2_s; equations: order 1 (s, column), then order 2 (s, column).
args = drop(commandLine, 1 + position(commandLine, a -> match("verify_cert", a)));
R0 = QQ[z]; K = toField(R0 / ideal(z^4 - z^3 + z^2 - z + 1)); z = sub(z, K);
value get args#0;
M = L -> matrix(K, apply(L, row -> apply(row, e -> sub(e, K))));
r = M relRows; sig = M sigmaRows; phi1 = M phi1Rows; sig1 = M sigma1Rows; y = M yRow;
S3of = phi -> matrix(K, join(
    flatten apply(6, i -> apply(4, c -> apply(64, col -> (a := col // 16; b := (col // 4) % 4; cc := col % 4;
        if cc == c then phi_(i, 4*a + b) else 0)))),
    flatten apply(6, i -> apply(4, a0 -> apply(64, col -> (a := col // 16; b := (col // 4) % 4; cc := col % 4;
        if a == a0 then phi_(i, 4*b + cc) else 0))))));
ok = (name, t) -> (stderr << (if t then "  ok   " else "  FAIL ") << name << endl; if not t then exit 1);
S3 = S3of r;
ok("(1) rank r = 6", rank r == 6);
ok("(1) rank S3 = 44", rank S3 == 44);
ok("(2) sigma S3 = 0, rank sigma = 4", sig * S3 == 0 and numrows sig == 4 and rank sig == 4);
unit = k -> matrix(K, apply(6, i -> apply(16, j -> if 16*i + j == k then 1 else 0)));
vec = phi -> transpose matrix {flatten entries phi};
L3 = gens ker S3;                                         -- spans the annihilator of R(x)V + V(x)R
Cond = fold((P, Q) -> P | Q, apply(96, k -> transpose matrix {flatten entries (sig * S3of(unit k) * L3)}));
HomRR = fold((P, Q) -> P | Q, flatten apply(6, i -> apply(6, j ->
    vec matrix(K, apply(6, k -> if k == i then flatten entries r^{j} else toList(16:0_K))))));
Bv = fold((P, Q) -> P | Q, flatten apply(4, p -> apply(4, q -> vec matrix(K, apply(6, i -> apply(16, col -> (
    a := col // 4; b := col % 4;                          -- derivation x_q -> x_p applied to r_i
    (if a == p then r_(i, 4*q + b) else 0) + (if b == p then r_(i, 4*a + q) else 0))))))));
rH = rank HomRR;
ok("(3) dim Hom(R,R) = 36", rH == 36);
ok("(3) dim T_q D_3 = 96 - rank Cond - 36 = 16", 96 - rank Cond - rH == 16);
ok("(3) dim orbit = rank(Hom + B) - 36 = 15", rank(HomRR | Bv) - rH == 15);
P1 = S3of phi1;
ok("(4) phi1 tangent: sigma1 S3 + sigma S3(phi1) = 0", sig1 * S3 + sig * P1 == 0);
ok("(4) phi1 not in Hom(R,R) + orbit", rank(HomRR | Bv | vec phi1) == rank(HomRR | Bv) + 1);
A = mutableMatrix(K, 512, 480); b = mutableMatrix(K, 512, 1);
sP1 = sig * P1;
for s to 3 do for col to 63 do (
    b_(64*s + col, 0) = - sP1_(s, col);
    for row to 47 do (A_(64*s + col, 96 + 48*s + row) = S3_(row, col);
                      A_(256 + 64*s + col, 96 + 48*s + row) = P1_(row, col);
                      A_(256 + 64*s + col, 288 + 48*s + row) = S3_(row, col)));
for k to 95 do (Mk := sig * S3of(unit k); for s to 3 do for col to 63 do A_(256 + 64*s + col, k) = Mk_(s, col));
A = matrix A; b = matrix b;
ok("(5) y A = 0", y * A == 0);
ok("(5) y b != 0", (y * b)_(0, 0) != 0);
stderr << "VERIFIED " << familyName << ": the order-2 lifting system is inconsistent (y b = " << toString (y*b)_(0,0) << ")" << endl;
