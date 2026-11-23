# final1122/hopf: the bi-Galois non-regularity test [HNVVW, arXiv:2507.05612, Thm 3.3.5] (handoff item 2b)

For a nondegenerate twisted superpotential f: A(f,2) is Koszul AS-regular <=> GL_4(e_poly, f) != 0.  A GB of
GL_4(e,f) containing 1 proves A is NOT regular (over the field of the computation); growth is only evidence.

- `glmef_lib.m`: GL_m(e,f) relations (2.5) (generators a_{ji}, b_{ij}, D, D^-1), SignPot (polynomial ring), HopfTest
  (degree-truncated noncommutative GB, `GroebnerBasis(rels, d)` on a FreeAlgebra; accepts inhomogeneous input).
- `ctrl3.m`: dimension-3 controls over Q (x^3+y^3+z^3: 1 in GB at degree 4; polynomial ring grows).  The 11-08 controls
  of claude-chat (`fromClaude/glm/glm_test`, GF(7681)) are in m2box ~/scratch/glm/*.log: the paper's Table 1 examples are
  reproduced; generic symmetric quartic in dimension 4: 1 in GB at degree 6.
- `stageGL_tail.m` + `make_gl.sh J SEED DMAX [SRC]`: at an exact random point (spec_block.m) of family J: f spanning
  R V V cap V R V cap V V R (must be 1-dim), nondegeneracy (4 contractions independent), d^2(kf) = R; reduction mod a
  degree-1 prime p ~ 10^4 of the number field; HopfTest up to DMAX.  Logs `jobs/*.gl.log` (GLPOT, GLVERDICT lines).

Results: see `fromClaude/ANSWERS_final1122.md`, item 2b.
