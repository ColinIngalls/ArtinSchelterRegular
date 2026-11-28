// normal-form helpers (Magma).  Needs: K, idx, pair, singles.
function NmatOf(M0, a, pair)
  b1 := pair[1]; b2 := pair[2];
  cols := [idx(a,b1), idx(a,b2)];
  perm := cols cat [ j : j in [1..16] | j notin cols ];
  Mp := Matrix(BaseRing(M0), 6, 16, [ [ M0[i, perm[j]] : j in [1..16] ] : i in [1..6] ]);
  Ep := EchelonForm(Mp);
  if Rank(Submatrix(Ep, 1, 1, 2, 2)) lt 2 then return false, _; end if;
  return true, Matrix(BaseRing(M0), 2, 2, [ Ep[i, Index(perm, idx(bb, a))] : bb in [b1, b2], i in [1, 2] ]);
end function;
// eigenbasis transform; evs must be given (ordered) in the field F of M0
function EigenTransform(M0, pair, Nm, evs)
  F := BaseRing(M0); b1 := pair[1]; b2 := pair[2];
  Pm := Transpose(Matrix(F, 2, 2, &cat[ Eltseq(Basis(Kernel(Transpose(Nm - ev*IdentityMatrix(F, 2))))[1]) : ev in evs ]));
  Q := IdentityMatrix(F, 4);
  Q[b1,b1] := Pm[1,1]; Q[b1,b2] := Pm[1,2]; Q[b2,b1] := Pm[2,1]; Q[b2,b2] := Pm[2,2];
  return EchelonForm(M0 * KroneckerProduct(Q, Q)), Q;
end function;
function Wt(Mg, i, j)   // weight (Z^4) of coefficient (row i, col j) relative to the row pivot
  piv := Min([ c : c in [1..16] | Mg[i,c] ne 0 ]);
  w := [0,0,0,0];
  pi1 := (piv-1) div 4 + 1; pj1 := (piv-1) mod 4 + 1; k := (j-1) div 4 + 1; l := (j-1) mod 4 + 1;
  w[k] +:= 1; w[l] +:= 1; w[pi1] -:= 1; w[pj1] -:= 1;
  return w;
end function;
function Support(Mg)
  S := [];
  for i in [1..Nrows(Mg)] do
    piv := Min([ c : c in [1..16] | Mg[i,c] ne 0 ]);
    for j in [1..16] do if j ne piv and Mg[i,j] ne 0 then Append(~S, <i,j>); end if; end for;
  end for;
  return S;
end function;
// choose 3 support entries whose weights generate the full weight lattice (rank r <= 3)
function ChooseNormalisers(Mg, S)
  W := [ Wt(Mg, s[1], s[2]) : s in S ];
  Lfull := sub< StandardLattice(4) | [ StandardLattice(4)!w : w in W ] >;
  r := Rank(Lfull);
  for T in Subsets({1..#S}, r) do
    Ts := Sort(Setseq(T));
    Lt := sub< StandardLattice(4) | [ StandardLattice(4)!W[t] : t in Ts ] >;
    if Rank(Lt) eq r and Index(Lfull, Lt) eq 1 then return [ S[t] : t in Ts ]; end if;
  end for;
  return false;
end function;
// invariant coefficients: c_m * prod c_s^(-n_ms)
function TorusInvariants(Mg, S, Snorm)
  Ws := Matrix(Integers(), [ Wt(Mg, s[1], s[2]) : s in Snorm ]);
  inv := [];
  for m in S do
    w := Vector(Integers(), Wt(Mg, m[1], m[2]));
    n := Solution(Ws, w);
    v := Mg[m[1], m[2]] * &*[ Parent(Mg[1,1]) | Mg[Snorm[t][1], Snorm[t][2]]^(-n[t]) : t in [1..#Snorm] ];
    Append(~inv, v);
  end for;
  return inv;
end function;
