# st112_222_8g2 and st112_222_10g2 are not separate components (2026-11-28)

- st112_222_8 and st112_222_10 (stratum 112, combination (2,2,2)) were NO_POINT components over Q(s); `split_torsion.py`
  cut each into two pieces g1, g2 over Q(i)(u1) with chart parameter u1, s = u1^2.
- `split_ideals.out` (Magma, ideal equality over Q(i)(u1)): the prime of 8g1 with u1 -> -u1 is the prime of 8g2, and the
  same for 10g1 / 10g2.  u1 -> -u1 is the deck transformation of s = u1^2, so each pair is ONE component, met twice.
- `F84_is_F83_at_minus_u1.out` (M2): the generic relations satisfy old-F84(p, u1) = F83(p, -u1) identically.
- `NFCERT_old_F84.m(.log)`: old F84 has the same normal form as F83 (exact).
- Counting since the merge: one component each, through st112_222_8g1 (= F83, maximal) and st112_222_10g1
  (non-maximal); 8g2 and 10g2 are dropped (`MERGED` in `classify/make_paper_data.py`).  Old labels F85..F92 -> F84..F91.
