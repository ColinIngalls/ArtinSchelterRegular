# Kodaira–Spencer rank vs family dimension, all 464 candidate components (v39 handoff §1, 11-23)

Sources:
- `classify/status_1024/candidates.json`: fields `KSrank`, `family_dim`, `KS_via_galois`;
- point runs: `classify/status_1024/logs_KSp/` (`stageKSp_tail.m`, two seeds);
- generic runs: `classify/stageK/*.log`, `classify/stageRC/*_KS.log` (KSVERDICT);
- the four components of the final round: `final1122/item3/gen/*_KS.log` (generic) and
  `final1122/item3/genjobs/*.ob2.s{1,2}.log` (OB2DIMS, at a point).

"Point" always means an exact computation over a number field after substituting random integers (1..50 or
1..60) for the parameters. `stageKSp_tail.m` and the `ob2` jobs of item 3 do the same thing; v39 calls the first
"random point".

## The four added in the final round

| component | KS rank | family dimension | agree | where |
|---|---|---|---|---|
| st096_2211_20 | 1 | 1 | yes | generic point (`final1122/item3/gen/st096_2211_20_KS.log`: HH2 3, KSrank 1) |
| st096_2211_21 | 1 | 1 | yes | generic point (`final1122/item3/gen/st096_2211_21_KS.log`) |
| st095_2211_9 | 2 | 2 | yes | exact point, 2 seeds (`genjobs/st095_2211_9.ob2.s{1,2}.log`: KSrank 2, HH2 4); the generic KS run did not finish |
| st117_222_2 = F92 | 1 | 1 | yes | exact point, 2 seeds (`genjobs/st117_222_2.ob2.s{1,2}.log`: KSrank 1 = HH2 1, dim Z 16 = dim B + KS: COMPONENT); the generic KS run did not finish |

## Totals

| | v39 (460) | now (464) |
|---|---|---|
| own KS verdict at the generic point | 434 | **436** |
| at a point (exact, random integer values) | 24 | **26** (24 + st095_2211_9 + F92) |
| no run of their own: Galois conjugate of a checked component (st120_222_5 ← st120_222_4; st120_222_22 ← st120_222_23) | 2 | 2 |
| **total** | 460 | 464 |

Of the 24 point-only components: the 26 components with `logs_KSp/` runs, minus st073_2211_3 and st112_222_1, which
also have a generic verdict.

In the handoff's form: **436 at the generic point, 2 at an exact point, 24 at a random point, 2 Galois
conjugates.** The 2 + 24 are the same kind of computation, so "26 at an exact point (random integer values)" is
more accurate.

## Agreement: one exception class

KS rank = family dimension holds for every component **except the 4 obstructed rigid components**
st086_21111_7, _13, _34, _36 = F45, F47, F49, F51 (Galois conjugates). They have KS rank 1 (= HH2) and family
dimension 0, verdict COMPONENT. Their first-order deformation is obstructed at order 2 (Prop 9.1.1;
`classify/obcert/`), so D_3 is nonreduced there. This is not a contradiction, but the sentence "agree at the
generic point for 434" counts them as agreeing. Correct counts at the generic point: **432 agree + 4 obstructed =
436**.

The comparison in Appendix A ("KS rank equals the moduli dimension from the centralizer for all 434 candidates
with a verdict at the generic point") has the same exception. Suggested text: "… equals the family dimension for
all 436 candidates with a verdict at the generic point, except the four obstructed rigid components of
Proposition 9.1.1, where it is 1 and the family dimension is 0."
