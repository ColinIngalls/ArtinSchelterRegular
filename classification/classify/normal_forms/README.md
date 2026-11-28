# Normal forms of the maximal families (Appendix B), 2026-11-28

**Labels.** After the F83 = F84 merge (handoff HANDOFF_renumber_F84, later on 11-28) the labels are F1..F91: old
F85..F92 are now F84..F91 (`nf_spec.json`, `generic_relations.txt`, `cert/`, `battery/` file names, `nfcert.out`).
The battery logs F86_* and F91_* were run before the renaming and print F87NF / F92NF inside; `tools/` (the search that
produced the spec) still uses the old labels.

26 of the 91 maximal families are printed in Appendix B (`paper_data/maximal_relations.txt`,
`paper_data/tex/app_relations.tex`) in a normal form instead of the stage-C generic point.  Together they (with the
former F84) went from 36590 to 3853 printed characters; F91 alone went from 17991 to 246.  The other 65 families are
printed as before.

## Construction
A graded isomorphism commutes with the Nakayama automorphism, so it preserves the eta-eigenspaces.
- **kind gl2** (21 families): eta has one 2-dimensional eigenspace V2 = <x_b1, x_b2> (`pair`) and the gauge group
  is T^2 x GL(V2).
  - For a single x_a (`a`), the relation space contains x_a v + N_a(v) x_a (+ terms of the same weight), v in V2.
    N_a is a canonical endomorphism of V2.
  - New basis: the eigenvectors of N_a.  `lam` is the eigenvalue when it is not constant.
  - Then the torus normalisation: three support coefficients whose weights have index 1 in the weight lattice
    (`Sn`) are set to 1.  Every other coefficient is then a torus invariant.
- **kind torus** (5 families: F23, F54, F55, F71, F72): the 4 eigenvalues of eta are distinct, so only the torus
  normalisation applies.

Coordinates (number of coordinates = family dimension; number of non-branch coordinates = moduli column):

| name | meaning |
|---|---|
| s1, s2 | the stratum parameters (branch coordinates) |
| u1 | u1^2 = s1 (branch coordinate) |
| lam | the eigenvalue of N_a: the coefficient in x_a x_b1 + lam x_b1 x_a |
| mu (F91) | the coefficient of x4x1 in (iv) is -z mu |
| alpha, beta, gamma | torus invariants, i.e. coefficients of the printed relations |

F83: s1 = -1/lam^4, so lam is the branch coordinate.  The printed lines `s_j = <expr>` give eta in the coordinates.

## Exact certificate (`make_nfcert.py` -> `cert/F*.m`, Magma, `cert/run_all.sh` -> `nfcert.out`)
- **Start:** the stage-C generic point A(p) (`generic_relations.txt`). It equals the certified Mg exactly by the
  EXACTCHECK lines of 2026-11-22.
- **Target:** the printed normal form NF, parsed from `paper_data/maximal_relations.txt`.
- **Field:** the function field of p.  Some families are first reparametrised dominantly (`subst`, e.g.
  p4 = L^2 p6) so that the eigenvalues of N_a are rational.
- **Steps:**
  - both sides are put in canonical form (eigenbasis, both orders, + torus);
  - all torus invariants are compared identically;
  - the Jacobian of the coordinates X(p) is checked to have rank = number of coordinates, so X is dominant;
  - each `s_j = <expr>` line is checked identically.
- **Result:** `NFCERT F OK` for all 26, i.e. g(p).A(p) = NF(X(p)) for an explicit g(p) in GL4, and NF is generic on
  the family.
- **Other checks:**
  - `classify/make_relcheck_exact.py` now skips these 26 families and checks the other 65 as before (65/65 OK).
  - `paper_data/check_appendix_relations_exact.out` has 65 EXACTCHECK and 26 NFCERT lines.
  - `classify/check_appendix_relations.py` (mod p, reads the printed `s_j = ...` lines): 91/91 pass.

## Certificates on the normal forms (`battery/`, built by `battery/mkbat.py`)
Each job is the normal form at the generic point plus the stage-K, R and DOM-generic (LMAX 3) tails or the
stage-QC tail.

| family | QGB, 48 orders | stage R | DOM [0..3]^4 | QC |
|---|---|---|---|---|
| F91 | no | **CERTIFIED_REGULAR_BY_ORE** | **domain, lam = 0** | fail |
| F83, F86 | no | no | fail | fail |
| F23 | QGB (as before) | | fail | fail |
| F54, F55, F71, F72 | no | no | fail | fail |

- Skew-polynomial search (SKEWONLY, LMAX 5, `*_skew.m`): **F60, F81, F84 have gr A = O_q** in the normal-form basis
  (weights (0,0,0,1), (0,0,1,1), (0,0,1,1)); not found in the pipeline basis before.  F91: none in [0..5]^4.
- The F91 result is in `nf_certificates.json`, which `make_paper_data.py` reads: certificate Ore, domain Ore.
- For the torus-kind families these tests are torus-invariant, so the same results were expected (and obtained).

## F83 = old F84 (`f83f84/`), merged 11-28
- `split_ideals.out`: the prime of st112_222_8g1 with s1 -> -s1 is exactly the prime of 8g2.  The same holds for
  10g1/10g2.
  - In these pieces the chart parameter is u1, with stratum s = u1^2 (`SPLIT` in `make_paper_data.py`).
  - So the two pieces are one component of the stratum over the s-line, met twice, once from each square root of s.
- `F84_is_F83_at_minus_u1.out`: F84(p, u1) = F83(p, -u1) identically.
- The two normal forms are identical, and both NFCERT checks are exact.
- Merged in paper_data on 11-28 (author's decision): 8g2 and 10g2 are not counted (`MERGED` in `make_paper_data.py`);
  the old F84 certificate is `f83f84/NFCERT_old_F84.m(.log)`.

`tools/`: the scripts that produced `nf_spec.json` (fits on 40 + 80 exact points, then `gencert.py`, `tnf.py`,
`build_spec.py`, `prt/*.m` + `assemble.py` for the printed text).  Working directory: `fromClaude/nf_families/`.
