# Overnight rerun of the post-stage-B Magma logs (item 10, v42 P0): results

Run: m2box `~/scratch/rerun1123/`, 11-23 08:37 -> ALL_DONE 11-24 02:43 (P = 22, Magma V2.25-7, same seed as each
shipped log, see `README.md` section 4). Compared by `rerun_m2box/compare.py`; files copied to `rerun_m2box/`
(compare.tsv, compare_summary.txt, compare_diff.txt, results.tsv, noseed.txt). Analysis 11-26 (laptop session).

**Verdict: every shipped claim is reproduced. No DIFFERENT case changes a verdict used by the paper.**

## Summary (6108 jobs)

| outcome | jobs |
|---|---|
| IDENTICAL (after removing banner/timings) | 3954 |
| SAME_VERDICTS | 1814 |
| DIFFERENT (verdict lines differ) | 234 -> all explained below |
| TIMEOUT, same partial output, never finished originally either | 102 |
| TIMEOUT, originally finished | 4 -> explained below |

(15 old stageC logs carry no seed and were not rerun: `rerun_m2box/noseed.txt`.)

## The 234 DIFFERENT jobs

1. **stageR, 90 jobs: RTEST_D / RTEST_O lines missing in the rerun.** The shipped logs were made with
   `RunOnCertified := true` (extra argument of `make_stageR.py`: run the degeneration/Ore tests even when stage K
   already certified); the `.m` files were regenerated 10-11 without it, so the rerun stopped after KVERDICT
   (RVERDICT the same). **Rerun 11-26 of all 90 with `RunOnCertified := true;` prepended, same seeds
   (`rerun_stageR_roc.sh`, `compare_roc.py`, `compare_roc.txt`): 90/90 SAME_VERDICTS** (every RTEST_D/RTEST_O
   line, hence every Ore/degeneration certificate in `domain_certificates.md`, reproduced). ~2 min total.
2. **stageC, 103 jobs: DEAD_HILBERT -> DEAD_TWO_GENERATOR.** In each, the single VERDICT line differs and
   nothing else. The shipped logs predate the two-generator filter (added to the stage-C template 10-08), which
   runs before the Hilbert test; the rerun of the regenerated `.m` stops there. Dead either way (both are
   exact obstructions); no candidate gained or lost.
3. **stageU, 20 jobs: same containments, different permutation.** The UCONTAINED lines name the same targets
   with the same k's, only the coordinate permutation `pi` found first differs (several pi work). Checked:
   for all 20 the sets {target, status, k} agree, and URESULT is identical.
4. **Rerun finished, shipped log was cut short (20 jobs: the shipped verdicts are a prefix of the rerun's).** The
   extra lines agree with `paper_data/families.csv` (where these verdicts come from other logs):
   - stageK st114_222_13, st117_222_26, st120_222_46: KSVERDICT NOT_COMPONENT_TANGENT (families.csv: same, non-maximal);
   - stageU st093_2211_11 -> st091_2211_11 and st093_2211_12 -> st091_2211_10 CONTAINED (= in_closure_of);
   - stageKM st103_2022_1 (3 base changes), st103_2220_15 (6): KMVERDICT NO_FINITE_GB (F71/F72 stay uncertified);
   - final1122 item3 st117_222_2 (= F92) gen, domgen, ne, qc: NOT_PBW_NO_CERTIFICATE, DOM_FAIL, NE_FAIL, QC_FAIL
     (F92 uncertified, as in the paper);
   - item3 ob2 st096_2211_21 s2, st111_222_21: OB2VERDICT UNOBSTRUCTED_ORDER2 (non-maximal families, as used).
5. **item3 ob2 st095_2211_9.ob2.s1 (1 job): rerun segfaulted at 391 s** after OB2DIMS (identical to shipped);
   shipped has OB2VERDICT UNOBSTRUCTED_ORDER2. The s2 seed is SAME. Retried 11-26 on an idle m2box
   (`retry_1126.sh`, result below).

## The 4 originally-finished jobs that timed out

- stageC st112_222_8, st112_222_10 (600 s cap; originally 2-12 s, VERDICT NO_POINT): the regenerated `.m`
  (10-17, random-point Hilbert fallback) now finds a point and runs the Hilbert test (degrees 3-5 OK at the cap).
  Superseded: these NO_POINT components were split by torsion into st112_222_8g1/8g2 (F83/F84) and 10g1/10g2,
  which is what the paper uses.
- item3 gen st117_222_2_KS (F92, KS at a generic point): never finished originally (orig = -1); listed as
  INCOMPLETE only because the 4 h cap cut it before its first verdict line. F92 maximality uses OB2DIMS (point).
- hopf st117_222_2.s1.gl (F92 Hopf/GL test): shipped GLVERDICT NO_1_UP_TO_DEGREE degree 6 in 5.3 h; the rerun was
  2x slower under load (degree 5 446 s vs 229 s, GB sizes identical 11548) and hit the 12 h cap in degree 6.
  Retried 11-26 on an idle m2box (`retry_1126.sh`).

## Retries 11-26 (`~/scratch/rerun1123/retry.log`, logs `out_retry/`)

- st095_2211_9.ob2.s1: rc 0, no segfault, 347 s; all verdict lines identical to the shipped log, including
  OB2VERDICT UNOBSTRUCTED_ORDER2 extra=2 HH2=4 KSrank=2. The 11-23 segfault was transient (P = 22 load).
- hopf st117_222_2.s1.gl: rc 0, 18255 s (5.1 h), RETRY_DONE 11-26 22:38. **GLVERDICT 117 222 2 NO_1_UP_TO_DEGREE
  field=GF(10009) degree=6 #GB=50012**, identical to the shipped log (time 18889 s vs 18176 s shipped).

**All 4 originally-finished timeouts are now explained or reproduced; the rerun reproduces every shipped verdict.**
