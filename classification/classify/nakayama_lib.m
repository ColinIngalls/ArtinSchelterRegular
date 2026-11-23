// Nakayama automorphism of A = T(V)/(R) (dim V = D, R = rowspace Rm, columns w2(a,b) = (a-1)D+b) from the
// twisted superpotential: W4 = RVV cap VRV cap VVR (1-dim), (sigma (x) 1^3)(rot w) = w, rot = last factor first.
// Needs D and w2 defined.  Returns ok, sigma (sigma(x_j) = sum_i S[i,j] x_i), or false, dim W4 / -1.
// Nakayama sigma of A = T(V)/(R), R = rowspace Rm
function Nakayama(Rm)
    KN := BaseRing(Rm);
    n4 := D^4; idx := func< a, b, c, d | ((a-1)*D^3 + (b-1)*D^2 + (c-1)*D + d) >;
    nr := Nrows(Rm);
    function Emb(pos)   // R placed at factors pos, pos+1
        rows := [];
        for r in [1..nr] do for p, q in [1..D] do
            v := [ KN!0 : t in [1..n4] ];
            for a, b in [1..D] do
                x := Rm[r, w2(a, b)]; if x eq 0 then continue; end if;
                if pos eq 1 then v[idx(a, b, p, q)] +:= x; elif pos eq 2 then v[idx(p, a, b, q)] +:= x; else v[idx(p, q, a, b)] +:= x; end if;
            end for;
            Append(~rows, v);
        end for; end for;
        return RowSpace(Matrix(KN, #rows, n4, rows));
    end function;
    W := Emb(1) meet Emb(2) meet Emb(3);
    if Dimension(W) ne 1 then return false, Dimension(W); end if;
    w := Eltseq(Basis(W)[1]);
    // unknown sigma (s_{ij}: sigma(x_j) = sum_i s_ij x_i); (sigma (x) 1^3)(rot w) = w, rot w = sum w_abcd x_d x_a x_b x_c
    // coefficient of x_i x_a x_b x_c in (sigma(x)1^3)(rot w) = sum_d s_id w_abcd
    M := ZeroMatrix(KN, D^2, n4); rhs := Vector(KN, w);
    for i, dd in [1..D] do for a, b, c in [1..D] do
        M[(i-1)*D + dd, idx(i, a, b, c)] +:= w[idx(a, b, c, dd)];
    end for; end for;
    ok, s := IsConsistent(M, rhs);
    if not ok then return false, -1; end if;
    S := Matrix(KN, D, D, [ s[(i-1)*D + j] : j in [1..D], i in [1..D] ]);
    return true, S;
end function;

