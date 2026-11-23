# Exact closure links with a basis change in the centraliser of eta (stage Ug), 2026-11-21

Replaces the "ub2" links (`../status_1024/logs_U_ub2/`), whose basis change was computed at a random specialisation.

- `../stageUg_tail.m`: for a source family A (generic point over Ft = k(A), exact) and a target stratum B: unknown
  block-diagonal C in the centraliser of eta_A (blocks = equal generic eigenvalues; here always ONE GL_2 block) and u
  with u det C = 1; after C, a coordinate permutation pi and the Galois conjugation zeta -> zeta^k of the target:
  equations = coefficients of words outside B's allowed words + the generators of the saturated closure ideal of each
  target component, evaluated at (s, coefficients).  Groebner basis over Ft: if 1 is not in the ideal, it has a
  zero over the algebraic closure of Ft, so A lies in the closure of GL_4 . (target family)  (UGCONTAINED).
- `../make_stageUg.sh A B` (m2box): job = the ub2 job up to its OB2 block + the tail.  `jobs/*.ug.m` are the 63
  jobs as run; logs in `../status_1024/logs_Ug/` (UGSOURCE field + eta, UGTARGET chart, UGCLOSURE saturated ideals,
  UGTEST per (pi, k, component), UGCONTAINED, UGGB = the reduced Groebner basis of a proper ideal).
- `jobs.txt`: the 34 (root, target stratum) pairs for the 27 evidence-only roots; `jobs_rigid.txt`: the 29 rigid
  families whose exactness had relied on a ub2 link at a random point.
- Result: all 63 jobs have a certified containment (716 proper / 2116 non-proper tests; each job < 12 s per test).
  `../closure_sources.py` (STRICT=1: ub2 links never exact): 342 of the 344 non-maximal families exact, 0 evidence,
  2 unresolved (st120_222_6/30).  Theorem strata: 302 / 302 exact.
