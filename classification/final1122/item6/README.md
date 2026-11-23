# final1122 item 6: twisted tensor products and double Ore extensions for F71/F72. NEGATIVE (exact)

Both constructions need a 2-dimensional subspace Y of V carrying a relation, R ∩ (Y⊗Y) ≠ 0:
- a twisted tensor product B ⊗_τ C with B = k<U>/(r_U), C = k<W>/(r_W);
- a double Ore extension B_P[z1,z2; σ, δ, τ] over a regular B = k<Y>/(r) of dimension 2 [ZZ08].

Each also needs a second, necessary condition on Y.
- Double Ore extension: the relations z_j y − σ(y) z − δ(y) and z2 z1 − p12 z1 z2 − ... lie in Y⊗V + Z⊗Y + Z⊗Z,
  and their Z⊗Y parts span Z⊗Y. Equivalently:
  - dim R ∩ (Y⊗V) = 1;
  - (V/Y) ⊗ Y ⊆ π(R), where π: V⊗V → (V/Y)⊗V.
- Mirror condition for the opposite algebra: Y ⊗ (V/Y) ⊆ π'(R).
- Twisted tensor product: (U, W) satisfies the double Ore condition with Y = U, because w u − τ(w u) ↦ w ⊗ u.

`yy_locus.m2` (locus only) and `yy_doe.m2` (both conditions) run exactly over Q(ζ8). They cover all 6 affine charts
of Gr(2,4) and are decomposed over Q with z⁴ + 1 = 0 adjoined. Two points of each rigid family were used:
p = (1,1,1,1) and (2,3,5,7).

| | F71 | F72 |
|---|---|---|
| Y with R ∩ (Y⊗Y) ≠ 0 | finitely many (0-dimensional, components of degree 8 and 16) | finitely many (degree 8) |
| left condition (A) | fails at every Y | fails at every Y |
| right condition (A^op) | fails at every Y | fails at every Y |

Positive control `yy_doe_ctrl.m2`, the skew polynomial ring with q = (2,3,5,7,11,13): it finds the 6 coordinate
pairs, and all of them pass both conditions.

Conclusion:
- F71 and F72 are not twisted tensor products of two 2-dimensional regular algebras, for any splitting V = U ⊕ W.
- They are not left or right double Ore extensions of a 2-dimensional regular algebra generated in degree 1.
- This is exact at the two points. F71/F72 have moduli 0, so the claim holds for the generic member provided the
  points lie in the dense orbit; both have the generic Hilbert series.
