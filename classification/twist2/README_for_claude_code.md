# twist2: twisting the Nakayama automorphism to prime-power order

From claude-chat, 09 Oct 2026. Pure Python 3 (numpy only for `bound5.py`; no sympy).
Results are summarized in `corollary_2power.tex`, which drops into Section 5 of the paper.

## Files

| file | what it does | runtime |
|---|---|---|
| `strata_lib.py` | Smith normal form with transforms (`snf`), unimodular inverse, row HNF, lattice membership | library |
| `strata.py` | Enumerates all closed atom sets in dim 4 (10598). Applies cascade + connectivity. Enumerates branches (T, c), where c is a character of Lambda^sat/Lambda. Counts strata up to S4 x Gal via the kernel lattice. Writes `strata.pkl`. | ~1 min |
| `twist2.py` | For each of the 136 strata: branch order m, minimal-order torsion point eta0, power twist e (n or n^2), eta' of order 2^k. Writes `rows.pkl`. | seconds |
| `canon.py` | Rank < 4 strata: replaces eta' by the simplest point of order 2^k in the twisted branch (fewest nontrivial coordinates, then lex-min up to S4 x Gal). Writes `rows2.pkl`. | ~1 min |
| `nofilter.py` | Same branch computation over all closed sets, with no domain filters: max v_2(m) = 5. | ~1 min |
| `check32.py` | The order-32 stratum: contains Caines Case 2 up to S4; eta' restricts to Caines 2's lattice with order 4. | seconds |
| `bound.py n d` | Cheap universal bound: max over linearly independent atom subsets S of v_p(exponent of Tors(Z^n/ZS)), p dividing d. Gives 2 (=3^2) for `3 3` and 5 (=2^5) for `4 4`. The latter matches `nofilter.py`, so the bound is tight in dim 4. | seconds |
| `bound5.py` | Dim 5 version of `bound.py` with a numpy determinant prefilter over all 2.5e8 independent 5-subsets. Output in `bound5.out`: max v_5 = 3, i.e. order 125. | ~5 min |
| `tight5.py` | Checks the dim-5 bound is attained by a genuine branch: T = {(0,0,0,1,4),(0,0,1,3,1),(0,1,3,0,1),(0,4,1,0,0)} has torsion Z/125, and 100 order-125 characters cut out exactly T. eta0 = zeta_125^(0,91,11,121,1). | seconds |
| `strata_2power_twist.csv` | One row per dim-4 stratum (136): rank, atom set, m, N, eta0 exponents, k, e, eta' exponents, canonical form. | data |
| `corollary_2power.tex` | Lemma (minimal order in a branch), corollary, proof, remark, Table of the 31 values of eta'. | text |

## Checks already done
- `strata.py` reproduces exactly 1/6/41/88 = 136 strata, with the connectivity test using
  **cyclically adjacent letters** of supported words.
- **Discrepancy with the old Magma code.** The old Magma `ConnectivityCheck` makes a clique on all
  four letters of each word, which is a weaker filter and gives 143. Harmless, but the paper's
  Lemma (connectivity) is the adjacent-pair version.
- U10 (eta = zeta_24^(1,5,9,13)) maps to zeta_8^(3,7,3,7), which is the table entry (1,1,5,5) in mu_8.

## Mathematical points to verify
- **Power twist.** Twisting by mu^j gives mu -> mu^{4j+1} (RRZ, using hdet mu = 1; theorem number to check).
  Since 4j+1 is odd, the convention eta = +-mu^{+-1} does not matter.
- **General dimension d.** The power twist is mu -> mu^{dj+1}. Using e = n^{phi(d)} removes every
  prime not dividing d.
- **k is an upper bound, not an invariant.** k is computed from S(eta). A sharper version computes
  it from the closure of the atoms in the SUPPORT of omega, per component. Example: the order-32
  eta occurs via Caines 2 algebras, which twist down to order 4.

---------------------------------------------------------------------------

# Plan: dimension-5 domain version (NOT run yet)

Goal: the dim-5 analogue of the 136-strata list and of Table 2power (5-power orders),
under the domain hypothesis. The non-domain bound (order <= 125) is already done.

## Setup
- 5 generators. Assuming GK-dimension 5, the Hilbert series argument forces n = 5 and
  H_{A^!} = (1+t)^5, so dim R = 10.
- omega in V^{(x)5}, with Phi_eta(w1..w5) = eta(w5) w5 w1 w2 w3 w4. C5-orbits have period 1 or 5.
- 126 atoms: 121 contents of size 5 other than 5e_i (period 5), plus the 5 vectors e_i
  (orbit {x_i^5}).
- Each word's coefficient in b_O is a single eta-monomial (period 5 orbits have 5 distinct words).
- Relation matrix: rows = contracted triples (w1,w2,w3), 125 rows; columns = kept pair (w4,w5),
  25 columns. Regularity needs rank 10. Other consecutive choices of kept pair give the same
  supports up to rotation.

## Steps
1. **Closed atom sets** T = A cap ZT in Z^5. The number is unknown and possibly large, so do NOT
   reuse the naive BFS of `strata.py`. Instead:
   - BFS over S5-orbit representatives only: expand the canonical representative with all 126
     atoms, then canonicalize (min over 120 perms of the sorted tuple).
   - Closure via SNF coordinates, vectorized: W = A V; atom in ZT iff W[:, r:] == 0 and
     W[:, i] % d_i == 0.
   - First run with a progress counter to estimate the total before committing.
2. **Filters at the generic support** (all orbits in Orb(T) alive). These are valid because
   smaller supports only make them stronger.
   - **Cascade:** a row (w1,w2,w3) with exactly one alive word kills that word's orbit. Iterate.
     Vectorize with a 125x3125 row-incidence matrix.
   - **Growth (support lemma).** Let G^c be the directed graph on {1..5}, with loops, whose edges
     a->b are the monomials x_a x_b NOT occurring in any relation. A monomial occurs iff (a,b) is
     cyclically adjacent in some alive word. Words avoiding all occurring monomials are linearly
     independent in A. So A has exponential growth if some strongly connected component of G^c
     has more edges than vertices (i.e. is not a single cycle). Kill those T.
   - The dim-4 filter "every vertex has degree >= 2" is the special case: a vertex with two
     non-neighbours gives an SCC with 4 edges on 3 vertices. In dim 5 the analogue is degree >= 3.
   - **Worth re-running in dim 4 with the SCC version:** it may cut below 136. If it kills a
     stratum that has certified candidates, something is wrong.
3. **Branches** (T, c): characters c of Lambda^sat/Lambda with A cap ker c = T. Count strata up to
   S5 x Gal by canonical HNF of the kernel lattice over the 120 permutations, as in `strata.py`.
4. **Optional generic-rank filter, per branch.** Generic point eta = eta0 * (random torus element),
   random c_O. Need rank M >= 10. Use F_p with p = 1 mod N, or complex floats with SVD.
5. **Power twist** with e = n^4 (n = prime-to-5 part of the branch order). Canonicalize eta' in
   mu_{5^k}^5 up to S5 x Gal, as in `canon.py`. Expect k <= 3.

## Not yet needed
- Two-generator (Segre) conditions, block structure, and the rank-combination machinery. These
  belong to a dim-5 stage B and are out of scope here.
