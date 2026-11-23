# Twist-minimal witnesses of Corollary 13.2.8(1): certificate manifest (2026-11-21)

Paths are relative to `fromClaude/twist2/`.  η'-values are written as in Table 8 (η = −ν; exponents of $i$ for
order 4 and of $\zeta_8$ for order 8, up to $S_4$ and Galois).

## How each row is proved

For a witness W with η_W diagonal (Lemma 13.2.9):
1. **Completeness of automorphisms, for every twist** (Aut(W^g) ⊆ G for all g ∈ G), proved by one of:
   - **[F]**: G finite mod scalars.  For each g, every σ ∈ C(η_{W^g}) with σ ⊗ gσg⁻¹ preserving R is diagonal: 1 ∈ I + (uv − 1) for each off-diagonal entry u.
   - **[P] / [P\*]**: G a finite union of cosets θλ(G_m) × scalars.  g is written with a Laurent variable s, and eigenvalue collisions are imposed by (η'_i(s) − η'_j(s))σ_ij = 0.  No off-diagonal entry survives for any s.  [P\*] means the same computation in the eigenbasis of the maximal torus of Aut(W) ∩ C(η) (repeated eigenvalue).
   - **[A]**: Aut(W) finite mod scalars, listed explicitly (zero-dimensional ideal, all points), and closed under twisting.
2. **Lower bound.**  By (1), every twist of W is W^g with g ∈ G.  So
   $o_{\min}(W)=\min_{g\in G}\operatorname{ord}(\mathrm{hdet}(g)^{-1}g^4\eta_W)$, which is the minimum of the class
   orders of the cosets (Lemma 13.2.3); this is a finite computation.  **This is the lower bound.**
3. **Realisation.**  Twisting by $G^0$ moves η to every point of its coset, so every point of minimal order in a
   coset is η_{W'} for a twist-minimal twist W'.  `cc_all_values_1121.py` lists all such values, up to $S_4$ and
   Galois.
4. **General member.**  Two checks:
   - The relation matrix has rank 6 at the point; this is asserted in every tail.
   - The $C_\eta$-orbit of the point has the dimension of the component (`orbit/`), so the point lies in the dense orbit.

## The seven rows

| # | η' (Table 8) | S(η') | witness | method | point used | automorphism log | lower bound: min over G | orbit check (orbit / component; stabiliser) |
|---|---|---|---|---|---|---|---|---|
| 1 | (0,0,1,2), order 4 | st108 | st108_2211_2 | [A] | SetSeed(1): p = (10,49,28,46,41,44) | `aut/logs/st108_2211_2.finaut.log`: 32 points (radical, degree 32), abelian, "Aut(A^g)=G for all g: true" | all 32 twisted η have order 4 → o_min = 4 | 5/5; 1 |
| 2 | (0,1,2,2), order 4 | st105 | st104_2211_19 | [P\*] | SetSeed(1): p = (10,49,28,46,41); also aut point (7,44,28,4,36) | `pstar1121/st104_2211_19.param.log`: 4 finite cosets × 2-dim torus, nondiag_pairs = 0 in every coset | single coset of class order 4 (`cc_newbasis_all.txt`) → o_min = 4 | 4/4; 2 |
| 3 | (0,1,1,3), order 4 | st109 | st104_2211_19 (also st109_2211_7–10) | [P\*] | as row 2 (st109: SetSeed(1)) | as row 2; `pstar1121/st109_2211_*.pstar.log`: 4 cosets each, nondiag_pairs = 0 | 4 → o_min = 4; value reached by the same coset (`cc_all_values_1121.json`) | 4/4; 2 |
| 4 | (1,1,2,3), order 4 | st106 | st104_2211_19 (also st106_2211_1–4) | [P\*] | as row 2 (st106: SetSeed(1)) | as row 2; `pstar1121/st106_2211_*.pstar.log`: 4 cosets each, nondiag_pairs = 0 | 4 → o_min = 4; value reached by the same coset | 4/4; 2 |
| 5 | (0,1,2,3), order 4 | st101 | st074_220110_5 | [P] | SetSeed(1): p = (10,49,28), then s = 1 | `aut/logs/st074_220110_5.param.log`: 2 finite cosets × torus, nondiag_pairs = 0 | coset order 4 → o_min = 4 | 2/2; 2 |
| 6 | (1,1,1,1), order 4 | st134 | st077_21111_2 | [F] | p = (33,30,15,46) (AUTSPEC) | `aut/logs/st077_21111_2.aut.log`: 5 twists, nondiagonal = [] for each | twisted ν orders 20, 20, 20, 4, 20; odd part removed by a power twist → o_min = 4 | 3/3; 1 |
| 7 | (1,3,5,7), order 8 | st103 | st103_1212_4 | [F] | p = (44,58,56,44) (AUTSPEC); M2 run p = (22,11,27,5) | `aut/logs/st103_1212_4.aut.log` (+ M2 `aut/st103_1212_4.m2`): 4 twists, nondiagonal = [] | all four twisted ν of order 8 → o_min = 8 | 3/3; 1 |

Notes:
- **Rows 3 and 4 (new in v24).**
  - The lower bound $o_{\min}\ge4$ is the same exact computation as row 2.  Aut(W^g) ⊆ G for every g ∈ G, from the
    [P\*] log, so the minimum over G (= 4) is the minimum over all twists.
  - The coset of st104_2211_19 contains points of order 4 with the four values of rows 1–4 (`cc_all_values_1121.json`).
  - The st106/st109 runs are independent confirmations.  Their own diagonal twists in the pipeline basis reach rows
    4/3 directly.
- **Stabiliser dimension.**  It equals dim C_η − orbit dimension, and agrees with the LIE / dimAut lines of the witness
  logs.
- **Commands:** `run_orbit.sh J seed|aut VALS` (orbit/), `pstar1121/run.sh J`, `cc_run_finaut.sh`, `cc_run_param.sh`,
  `cc_run_aut.sh`.  All are on m2box in `~/scratch/classify/twistaut/`, and all are Magma except the M2 check of row 7.
- **Freeze.**  To be rerun once more against the frozen code snapshot when the classification code moves to the
  companion repo (reviewer v24, item 2).
