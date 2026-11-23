# final1122 item 3: the 8 unclassified components

## Why they were unclassified
Stage C computes `GBQ := GroebnerBasis(Q)`, the reduced GB over K = Q(ζ_N), right after method (a) fails, and it
never finishes for these primes. As a result:
- methods (c) and (d) were never tried;
- method (a) uses the first algebraically independent coordinate set it finds, which can have fibre degree > 1.

By contrast:
- Magma's Dimension(Q) is instant (probe/);
- M2 computes a GB over Q[c, z]/(Φ_N) in 0.1 s (geom/gb110.m2).

## Tools
- `ptsearch_tail.m`: fix dim Q coordinates to small integers and decompose the 0-dimensional fibre over K. It keeps
  K-points p where every generator vanishes, the Jacobian rank equals the codimension (smooth), and the
  coordinates that are nonzero on the component are nonzero at p.
- `ptsearch2_tail.m`: the same, but also accepts fibre components of residue degree 2..10 over K. It uses the shape
  lemma, with a coordinate that is nonzero on the component as the last lex variable.
- `make_gen.sh J U`: stage C with method (a) forced to a coordinate set U whose fibre has degree 1, giving a
  rational generic point.
- `make_gentests*.sh`: twist test, order-2 test, NE, QC and generic DOM from that generic point.
  - The point KS rank is read off OB2DIMS at a random point; Prop 9.2 holds at a point.
  - `MaxGenericParams := 0` gives the Hilbert check at a random point mod p (generic ≤ expected), as in stage C.
- `spec_block.m`: specialise at a random exact point, then run the K/R/NE/QC tails there.
- `make_ptjob.py`: stage C at an explicit point over L = K[t]/(f). The KS directions are the tangent space
  ker Jac of V(Q).
- `geom/gen2gen.m2`: **exact generic two-generator test on the prime ideal**.
  1. Find 6 rows of the relation matrix that are independent at the generic point (a 6×6 minor ∉ Q).
  2. For each pair U, test whether all 5×5 minors of the block outside U⊗U lie in Q + (Φ_N).
  3. If they do, the generic R has ≥ 2 relations in k<U>, so the component is DEAD (two-generator lemma).
  - Control: st095_2211_9 gives ≤ 1 on every pair.

## Outcomes

| component | generic point | outcome |
|---|---|---|
| st095_2211_9 | RATIONAL (U = c1,2,5,6,11,12) | **certified candidate**: Hilbert = expected for d ≤ 8 (generic, exact); certified regular (Ore; NE); generic domain (Ore at λ = 0). KS at a point: HH2 = 4, KS rank 2 → NOT_COMPONENT_TANGENT; twist test COMPONENT_UP_TO_TWIST (2 twist directions fill the deficit, 2 seeds); order 2 UNOBSTRUCTED. Moduli 2. |
| st096_2211_20 | RATIONAL (c2,3,7,13,15) | **certified candidate**: Hilbert d ≤ 8 generic; regular (Ore; NE); domain. KS NOT_COMPONENT_TANGENT (HH2 3, KS 1, exact at the generic point); COMPONENT_UP_TO_TWIST (2 directions); order 2 UNOBSTRUCTED. Moduli 1. |
| st096_2211_21 | RATIONAL (c3,4,12,14,15) | same as st096_2211_20 (Galois/twist partner?) |
| st096_2211_22 | RATIONAL (c5,8,11,14,15) | **DEAD_HILBERT** at the generic point: dim A_3 = 22 > 20 (exact) |
| st110_2220_6 | none over K. Smooth points only over quadratic extensions; at one: dim A_3 = 22, two-generator fails | **DEAD_TWO_GENERATOR**, exact on the prime ideal: ≥ 2 generic relations in k<x1,x2> |
| st111_222_19 | smooth K-point; generic-point job still running | **DEAD_TWO_GENERATOR**, exact on the prime ideal: k<x2,x3> |
| st111_222_21 | all K-points on low-degree fibres are singular (double points); smooth points over a sextic extension: dim A_4 = 42, two-generator fails | **DEAD_TWO_GENERATOR**, exact on the prime ideal: k<x2,x3> |
| st117_222_2 | RATIONAL (c5,8,12,13,14,16,19) | **new MAXIMAL candidate**: Hilbert d ≤ 8 = expected at a random point mod p; KS at a point HH2 = 1 = KS rank 1 → **COMPONENT** (Prop 9.2; extra = 0 at the point ⇒ also generically). Regularity **uncertified**: at 2 exact points, no QGB (48 orders), no Ore, no NE (no degree-1 normal element), QC_FAIL, DOM_FAIL (LMAX 4); KM pending. Moduli 1. |

Notes:
- st111_222_21: mod 17, 41 and 73 the prime stays irreducible. Mod 10009, 33 of 34 points are smooth. It is
  generically smooth; only its small K-rational points are singular.
- The st110 and st111 deaths come from stage C's own two-generator lemma, now evaluated on the prime itself.

## Stage U / Ug for the 3 candidates (handoff 3(c)), DONE 11-22 night: `U/`
Targets (`U/targets.json`): the strata reached by the twists. Jobs come from `U/make_U.sh`, which writes copies of
make_stageU.py / make_stageU_ub2.py with the forced generic-point coordinates; the Ug jobs add stageUg_tail.m. The
logs are in `U/stageU/*.log`. Both tests are exact at the generic point.

| family | parents (exact) |
|---|---|
| st095_2211_9 | **F3 = st007_111111_2** (Ug), st021_111111_2 (Ug), st090_2211_7 (U, Ug) |
| st096_2211_20 | **F2 = st003_111111_2** (Ug), st010_111111_2 (Ug), st091_2211_11 (U) |
| st096_2211_21 | **F2** (Ug), st010_111111_1 (Ug), st091_2211_10 (U) |

All three are therefore non-maximal and placed. Six jobs hit the 3 h cap (st095 targets 72/80 Ug, st096 target
91); they are not needed.

## Still open
- st117_222_2 = F92: regularity certificate (GL screen, mod p: no 1 in the GB up to degree 6, #GB 50012, 5.2 h).
