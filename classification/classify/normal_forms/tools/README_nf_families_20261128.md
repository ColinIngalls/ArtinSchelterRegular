# Normal forms of the maximal families + certification reruns -- 2026-11-28

All normal forms: `normal_forms.md` (22 families).  F92 details: `../f92_normal_form/README.md`.

## Method (every family with a 2-dim eta-eigenspace V2 = <x_b1, x_b2>, singles x_a, x_c)
1. Graded isomorphisms commute with the Nakayama automorphism, so they preserve the eta-eigenspaces:
   the gauge group is T^2 x GL(V2).  For a single x_a the relation space contains
   x_a v + N_a(v) x_a (+ terms of the same eta-weight), v in V2; N_a is a canonical endomorphism of V2.
2. New x_b1, x_b2 = eigenvectors of N_a (eigenvalue order fixed by writing each as +-z^j s^k, or else the
   eigenvalue lambda is made a coordinate).  If disc(N_a) is not a square, the exact points are chosen
   so that it is (`mkpts.py --set=...`, e.g. F82 p4 = L^2 p6); then lambda is a coordinate and the
   normal form parametrises the moduli space up to lambda <-> other root (x3 <-> x4).
3. Torus: three (or fewer) coefficients whose weights generate the whole weight lattice (index 1, so no
   roots needed for the invariants) are set to 1 (`nf_lib.m: ChooseNormalisers`); every other coefficient
   is then a torus invariant (`TorusInvariants`).
4. The invariants are fitted as rational functions (degree <= 4) of family_dim coordinates on 40 exact
   random points (`gen_nf.py` -> Magma on m2box ~/scratch/f92nf), and re-fitted on 80 NEW points (seed 2000,
   `fresh/`): same formulas where the first run fitted (F83/F86 picked a different, equivalent coordinate;
   the table uses the fresh ones); F30, F60, F82, F85 only fitted on the fresh run (square-discriminant points);
   F35 fresh failed on 3 points where sqrt(s) took the other branch (fit x2x1 = 1/u holds on the rest).
   F87 also checked by hand-written normal form at 10 fresh points (`F87_check.m`: all invariants equal).
   Status: CONJECTURAL-but-overdetermined (fits), except F92 (exact iso at 6 points, `../f92_normal_form`).

Not done: F62, F63, F73-F76, F90, F91 (N_a scalar for every single -> needs another covariant; these are
already short, 300-430 chars); F54, F55, F71, F72, F33, F34 (four distinct eigenvalues: only the torus acts,
so a normal form only rescales and cannot change any certificate).

## Certification reruns
- **F92: CERTIFIED REGULAR BY ORE** in the eigenbasis (generic mu, and exactly at the mu0 of a point where
  F92(p0) = NF(mu0) is exact): A = B'[x3; sigma, delta], B' 3-dim regular by ATV.  Pipeline tails unchanged.
  (QGB 48 orders, KM deg 11/15, Test D, deg-2 normal elements: negative in the new basis.)
- F83, F84, F87 (certified only by the Koszul-complex computation): eigenbases of N_1, N_2 and the isotropic
  basis of the x1x2 quadratic form: no QGB / Ore / degeneration.  Exhaustive Ore search over ALL hyperplanes
  V' of V (`orehyp_tail.m`, 4 charts, ideal of 4x4 minors): EMPTY for F83, F84, F87 (non-empty for the F92
  control) -> no Ore-extension structure in any basis.  KM stays their certificate.
- F88/F89 (normal-certified) have Ore lines too (`oreline_tail.m`), not pursued.

## New finding: F83 = F84 (st112_222_8g1 = 8g2) up to isomorphism
- Their generic normal forms in (lambda, a) are IDENTICAL (40 + 80 independent points each), with
  coefficients in Q(lambda, a); F84 = Galois conjugate (z -> -z) of F83, so a Q-rational dense family
  forces closure(GL4.F83) = closure(GL4.F84).
- EXACT check at one point (`F83_F84_iso.m`, `_k3`): F83 at p = (3/7,-5/4,2/9,7/3,-1/6,5/2), u1 = -i/(4/3)^2,
  and F84 at u1 = i/lambda0^2, p3 = root of t^2 + 99/28 t + 10384546495/3824501184 (others fixed):
  all 14 torus invariants in the eigenbasis agree => F83(p) = F84(q) over Q-bar.
- Consistent with `notes/st120_unresolved_20261122.md` (Ug hits "pair up under u -> -u (8g1 <-> 8g2)").
  They were never compared in stage I (no stageI logs for 8g1/8g2).  If confirmed, the paper's count of
  maximal families drops by one (92 -> 91; G61/G62, T54/T55 merge).  NOT yet put into paper_data.
