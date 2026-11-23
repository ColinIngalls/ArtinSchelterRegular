-- st103_1212_4  N=8  M=8  support=[(0, 0, 1, 1), (0, 2, 2, 0), (0, 3, 0, 1), (1, 0, 3, 0), (1, 1, 1, 1)]
M = 8; N = 8;
R0 = QQ[y]; F = toField(R0/ideal((1)*y^0 + (1)*y^4)); z = y^(M//N);
setRandomSeed 1;
Xr = F[X_(1,1)..X_(4,4)];
p_1 = 22_F;
p_2 = 11_F;
p_3 = 27_F;
p_4 = 5_F;
relStrs = {"X_(1,2) + -z*K1.1*X_(2,1) + z*K1.1*p_3/p_4*X_(4,3)", "X_(1,3) + K1.1*p_1/p_4*X_(2,2) + -z^3*X_(3,1)", "X_(1,4) + -z^3*p_1*p_2/p_4^2*X_(3,2) + -z^2*K1.1*X_(4,1)", "X_(2,3) + -z*K1.1*X_(3,2)", "X_(2,4) + K1.1*p_2/p_4*X_(3,3) + z^3*X_(4,2)", "X_(3,4) + -z*K1.1*X_(4,3)"};
twists = {{0, 0, 0, 0}, {2, 4, 6, 0}, {4, 0, 4, 0}, {6, 4, 2, 0}};
nups = {{7, 1, 3, 5}, {3, 5, 7, 1}, {7, 1, 3, 5}, {3, 5, 7, 1}};
-- tail: needs M, N, F, z, Xr, p_i, relStrs, twists (exponents *M), nups (exponents *M)
use Xr;
rel = apply(relStrs, r -> value r);
Rm = matrix apply(rel, r -> apply(16, k -> (
        i := k // 4 + 1; j := k % 4 + 1; c := coefficient(X_(i,j), r); sub(c, F))));
assert(rank Rm == 6);
results = {};
for ti from 0 to #twists - 1 do (
    th := twists#ti; nup := nups#ti;
    Rt := matrix apply(6, r -> apply(16, k -> Rm_(r,k) * y^((M - th#(k % 4)) % M)));
    Q := transpose gens ker Rt;
    Big := F[s_(1,1)..s_(4,4), w, v];
    allowed := (a, b) -> nup#(a-1) == nup#(b-1);
    sig := matrix table(4, 4, (a, b) -> if allowed(a+1, b+1) then s_(a+1,b+1) else 0_Big);
    kron := matrix table(16, 16, (kl, ij) -> sig_(kl // 4, ij // 4) * sig_(kl % 4, ij % 4));
    E := sub(Q, Big) * kron * transpose sub(Rt, Big);
    zeros := flatten table(4, 4, (a, b) -> if allowed(a, b) then null else s_(a,b));
    I := ideal(flatten entries E) + ideal(det sig * w - 1) + ideal(zeros);
    offd := select(flatten table(4, 4, (a, b) -> if a != b and allowed(a, b) then s_(a,b) else null), x -> x =!= null);
    d := dim I - 1;   -- minus the free variable v
    bad := select(offd, u -> (gens gb (I + ideal(u * v - 1))) != matrix{{1_Big}});
    blocks := toString nup;
    print("TWIST " | toString th | " nu'*M=" | blocks | " dimAut=" | toString d | " offdiag_vars=" | toString(#offd)
          | " nondiagonal_possible=" | toString bad);
    );
print "DONE";
exit 0;
