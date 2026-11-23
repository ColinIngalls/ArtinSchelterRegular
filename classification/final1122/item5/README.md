# final1122 item 5: domain certificates at the generic point of the 91 maximal families

Everything here is exact, computed over the family's field F_t at the generic point.

## Method
`stageDOM_gen_tail.m` is appended to the stage-K source with the K and R tails (`make_domgen.sh`).
- It searches weights λ ∈ [0..LMAX]^4 for the initial space In = in_λ(R): the lowest-λ-weight parts of the
  echelonised relations, over F_t.
- It runs OreTest on In, for A and for A^op.
- A hit means B = T(V)/(In) = B'[x_i; σ, δ], where B' is AS-regular of dimension 3. This holds via ATV
  nondegeneracy, a QGB, or recursion. B' is a noetherian domain [ATV90 §8, ATV91 3.9], so B is a noetherian domain
  with H_B = (1−t)^{-4}.
- gr_λ A is a quotient of B with the same Hilbert series, so gr_λ A = B. By the filtration lemma (Lemma 8.5.1) the
  generic A is a noetherian domain.
- This holds on the dense open set where the leading coefficients used by InitialSpace (pivots of the echelon form
  over F_t) do not vanish.
- SKEWPOLY marks the case where In = span{x_i x_j − q_ij x_j x_i}, i.e. gr A = O_q.

`stageNEgen_tail.m` (`make_negen.sh`) handles families whose degree-1 normal element is not a coordinate:
- It solves for a normal element z = x_k + t x_l over F_t, using the gcd of the 5×5 minors of
  [π(x_j z); π(z x_i)] in F_t[t] and taking a linear factor.
- It changes basis so that x_l is replaced by z (A is unchanged up to isomorphism) and reruns the same search.
- The certificate is again the Ore degeneration in the new coordinates; normality of z is only used to find
  the basis.

## Results (logs: `jobs/`, `jobs6/` (LMAX 6), `negen/`, `ne/` (NE at random exact points), `skew/`)

| certificate at the generic point | families |
|---|---|
| A itself is an Ore extension (λ = 0) | 61 = 25 R = BY_ORE + 36 QGB families (these are also Ore) |
| Ore degeneration, λ ≠ 0, pipeline coordinates | 9 (BY_NORMAL ×7, BY_SKEW_CLIFFORD ×2) |
| Ore degeneration after the generic normal-element basis change | 9: F73–F80 (st105_2211_2–5, st108_2211_2–5), F86 (st120_222_1) |
| **total** | **79 / 91** |
| no certificate | 12: F23 st066_21111_11 (QGB), F33/F34/F35 (via known), F53 (skew Clifford), F54/F55/F83/F84/F87 (KM), F71/F72 (uncertified) |

The 12 failures:
- all have DOM_FAIL at LMAX 3 and at LMAX 6;
- at two random exact points, none of them has a degree-1 normal element (stage NE_pt), except as listed above;
- F87's generic normal-element job hit the 1 h cap, and F87 has no degree-1 normal element at a point.

Also certified: st120_222_6 (not one of the 91) is an Ore degeneration at λ = (1,1,0,0) at the generic point.
This is also a regularity certificate for it; see item 2.

Paper target: "the general members of 79 of the 91 maximal families are noetherian domains". 61 of these are
Ore families (Prop 8.4.1(b)), and 18 come from a degeneration to an Ore extension.

Skew-polynomial-only rerun (`skew/`, SKEWONLY, LMAX 5) = exact version of `check_qp_degeneration.py`:
- 35 of the 91 maximal families degenerate at the generic point to a skew polynomial ring O_q, i.e. gr A = O_q.
- All 35 are QGB families: 35 of the 37 QGB families. The earlier mod-p screen found 24.
- The two QGB families without an O_q degeneration are st066_21111_11, st112_222_1. st112_222_1 is nevertheless an Ore extension at λ = 0;
  F23 has no domain certificate.
