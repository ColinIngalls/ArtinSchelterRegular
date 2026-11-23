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
