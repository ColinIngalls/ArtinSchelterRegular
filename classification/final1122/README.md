# final1122: last computations before the freeze (handoff `fromClaude/HANDOFF_final_computations_20261122.md`)

Status 2026-11-22. Items 1, 2, 4 done. Item 2 found a new certificate type that certifies 3 families.

## Item 1: certify through closure links. NEGATIVE
- No family in `status_1024/candidates.json` has F71 (st103_2022_1), F72 (st103_2220_15) or st120_222_6 as a closure
  parent (`closure_of`).
- Possible child strata: st103 -> 130, 135, 136; st120 -> 123, 135, 136. All are EXCLUDED strata (no candidates).
- Finite twists of all three stay in their own stratum (`twist_target_strata`), so no child through a twist either.

## Item 4: split-piece audit. DONE (commit b30763e, files in `classify/ug_split/`, `AUDIT.md`)
- Only st120_222_30 changes status: it lies in the closure of st112_222_8g1 = F83 and st112_222_8g2 = F84.
  It is therefore NOT maximal.
- New links st120_222_16/17 -> st112_222_10g1/10g2. Both families already had parents, so no count changes.

## Item 2: certify a twist, plus the Ore-degeneration certificate. Logs in `item2/`
### F71/F72: NEGATIVE
- Twists: mod scalars the twist group is {(g, g^2, g^-1, 1) : g^4 = 1}. Jobs `make_tw.sh` + `twist_block.m`.
- On g = -1, i, -i (`jobs/`): no quadratic GB in 48 orders, NOT_PBW_NO_CERTIFICATE (R), NE_FAIL, QC_FAIL, KM
  NO_FINITE_GB at degree 11.
- On all 4 twists (`jobs2/`): KM NO_FINITE_GB at degree 17 (0.5-1 h each), DOM_FAIL.
- On all 4 twists, at 2 points, weights [0..7]^4 (`jobs4/`): DOM_FAIL.

### st120_222_6 under the unipotent twist exp(tN), t = 1, 7/3 (`jobs3/`, `twist_block_unip.m`)
- NE_FAIL, QC_FAIL, KM NO_FINITE_GB (degree 11).
- The DOM search succeeds, as it does for the untwisted family (t = 0), so the twist is not needed.

### NEW: regularity by Ore degeneration (`jobs3/*.dom.log`, `jobs5/`)
Tail `stageDOM_pt_tail.m`, written for the v29 domain item. At a point p of the family it searches weights
lam in [0..LMAX]^4 for an initial space In = in_lam(R_p) that passes OreTest. Passing means:
- B = T(V)/(In) is an Ore extension B'[x_i; sigma, delta];
- B' has 3 generators and 3 relations, is standard, and is ATV-nondegenerate, so B' is AS-regular of dimension 3.

Then B is AS-regular of dimension 4, hence Koszul with H_{B^!} = (1+t)^4.

B lies in the closure of the torus orbit of A_p, hence in the closure of the family. Generically H_{A^!} = (1+t)^4
and A^! is Frobenius (stage K). The propagation theorem (Thm thm:propagation) therefore makes the generic member
Koszul, and Smith's theorem makes it AS-regular. This is the same argument as Test D and stage NE; the only
difference is that the limit B is an Ore extension rather than QGB.

Stage R never ran this combination:
- DegenSearch only accepts QGB limits;
- OreTest is only applied to R itself.

Results on the 14 uncertified candidates of status_1024, 2 random points each, LMAX 5 (`jobs5/`, `make_dom.sh`):

| family | verdict |
|---|---|
| st120_222_6 | CERTIFIED: lam = [1,1,0,0], x1, delta = 0 (both points, and the NEVALS point of jobs3) |
| st120_222_48 | CERTIFIED: lam = [1,1,0,0], x1, delta = 0 (both points) |
| st117_222_28 | CERTIFIED: lam = [1,1,0,0], x1, delta = 0 (both points) |
| st089_2211_4, st101_0222_9/10, st101_2022_7/8, st103_1212_37/38, st120_222_30, st120_222_52, F71, F72 | DOM_FAIL |

Independent check (`chk/`):
- The relations R_p of st120_222_6 at the jobs3 point (over Q(zeta_6)) and In were exported (`t0chk.m`).
- M2 (`t0chk.m2`, mod 31 and mod 10009): A_p and B both have dims 1, 4, 10, 20, 35, 56, 84 through degree 6.

Consequences, before item 8 regenerates the counts:
- st120_222_6 is now certified regular. Its status is COMPONENT_UP_TO_TWIST, i.e. maximal up to a unipotent twist.
- Certified maximal families stay at 89/91; F71/F72 remain uncertified.
- The uncertified candidates drop from 14 to 11.

## Items 3, 5, 6 (2026-11-22 evening): see item3/README.md, item5/README.md, item6/README.md
- Item 3, the 8 unclassified components:
  - 4 dead, exactly: st096_2211_22 (Hilbert at the generic point); st110_2220_6 and st111_222_19/21
    (two-generator lemma on the prime ideal).
  - 3 certified-regular candidates that are COMPONENT_UP_TO_TWIST and unobstructed to order 2: st095_2211_9,
    st096_2211_20, st096_2211_21. The Ug test against the twist stratum is still open.
  - st117_222_2 is a new maximal candidate: KS COMPONENT; regularity uncertified, KM pending.
- Item 5: generic domain certificates for 79/91 maximal families. 35 of them have an exact O_q degeneration.
- Item 6: F71/F72 are neither twisted tensor products nor double Ore extensions (exact). Their 2-dimensional
  Y-loci are finite, and every Y fails the necessary condition.
