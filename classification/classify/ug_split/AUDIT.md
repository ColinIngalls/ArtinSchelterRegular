# Split-piece audit (handoff item 4), 2026-11-22

Families over an extended field: st112_222_8g1/8g2 (F83/F84), 10g1/10g2 (Q(i)(u), s = u^2) and st115_222_x36_1..6
(Q(zeta_36)).  Ug/U closure tests built their target blocks from the stratum's stage-B components, so these pieces
were never targets.

Possible children (non-maximal families with the atom-subset rule towards the stratum):
- stratum 115: none.
- stratum 112: 19.  st114_222_12/13/14: impossible by eigenvalues (eta = (s,1/s,1,1) in st114; every family of st112
  has eigenvalue -1 twice; eigenvalues of eta are continuous on the closure).  16 sources in st120 rerun with
  `stageUgS_tail.m` over Q(zeta_12) (st120_222_52: source field Q(zeta_6)(sqrt zeta_6) embedded), 64 tests each:

| source | hits |
|---|---|
| st120_222_30 | 8g1 (F83), 8g2 (F84)  -- NEW, resolves the family |
| st120_222_16, st120_222_17 | 10g1, 10g2 -- new links, both families already had parents (st042_21111_3, st066_21111_8) |
| 13 others (incl. st120_222_6) | none |

So: 16 x 64 = 1024 tests rerun; the only link that changes a status is st120_222_30.
Split pieces as possible parents of unplaced families: only st120_222_6/30 were unplaced; done above.
