# final1122 item 10: pre-freeze recheck (v42 review, P0), 2026-11-23

The v42 review (`fromClaude/koszul_v42_prioritized_next_steps.md`) asks for a clean-checkout audit and a
certificate-to-claim audit before the freeze. Done here, on the companion repo at **2cb8c3ef** (fresh clone).

## 1. verify_quick.sh on a fresh clone (pc211): 10/10 PASS, 58 s
`verify_quick_fresh_pc211.txt` (with machine and versions: Ubuntu 25.10, Python 3.13.7, numpy 2.2.4, M2 1.25.06;
the release was built with Python 3.10 / numpy 1.21 / M2 1.26.06, so this is also a different-versions check).

## 2. Certificate-to-claim audit: 0 problems
`audit_manifest.py CLASSIFICATION_DIR OUTDIR` -> `audit_manifest.md` / `.json`. Reads only shipped data and logs and
traces every claim to the log line carrying it, with its field (generic / point / mod p):
- maximality, 92 families: 81 generic (KSVERDICT) + 10 point (F83-F87 KSPVERDICT, F92 OB2DIMS 16 = 15 + 1 on 2 seeds,
  F45/F47/F49/F51 order-2 obstruction) + 1 Galois conjugate (F89 via F88)  (= Remark 9.1.3: 81 + 6 + 1 + 4);
- regularity, 89 certified: 66 computed generically (QGB, Ore, known) + 23 computed at one exact point with the
  generic conclusion by Thm 8.3.1 (normal 15, skew Clifford 3, Koszul complex 5); uncertified F71, F72, F92;
- 346 closure links: each has a UCONTAINED (342) / UGCONTAINED (3) / UGSCONTAINED (1, st120_222_30) line into a member
  of the parent named in families.csv, and every parent is maximal or resolved;
- Appendix B: 92/92 EXACTCHECK ... OK; regenerating `relcheck/F*.m` from the current `maximal_relations.txt`
  (`make_relcheck_exact.py`) gives byte-identical jobs;
- 8/8 obstruction certificates VERIFIED; F92's MANIFEST entry and logs present; 79/79 domain families listed in
  `final1122/item9/domain_certificates.md`; all counts equal summary.json.

## 3. Macaulay2 / Python certificates rerun on pc211 (`run_m2_pc211.sh`, outputs `m2_pc211/`): all reproduce
- `item3/geom/gen2gen.m2` (exact two-generator test on the prime ideal), 4 components x 6 pairs: identical verdicts
  to `gen2gen_all.out` (DEAD for st110_2220_6 {1,2}, st111_222_19/21 {2,3}); control st095_2211_9 <= 1 on all pairs.
- `item2/chk/t0chk.m2`: A_p and B dims 1,4,10,20,35,56,84 mod 31 and mod 10009 (as in item2 README).
- `item6/yy_*.m2`: F71/F72 all 28 Y fail both double-Ore/TTP conditions; positive control passes on all 6 pairs.
- `twist2/bound5.py`: identical to `bound5.out` up to timings (v_5 = 3).

## 4. Overnight rerun of every post-stage-B Magma log (m2box, `rerun_m2box/`)
Every job X.m with a shipped log X.log in relcheck, stageK/RC/KSp, stageU/Ug, ug_split, stageR/NE/QC/KM, stageC,
final1122 item2/3/5 and hopf (6108 jobs, ~114 CPU-h) rerun with the SAME Magma seed (from the log header), Magma
V2.25-7 as originally, from one directory holding the (identical) SolvePipeline.m + param_elim.m; logs in m2box
`~/scratch/rerun1123/out/`, compared by `compare.py` (IDENTICAL after removing banner/timings, else SAME_VERDICTS or
DIFFERENT). Caps: 3x the original time (>= 10 min, <= 12 h); jobs that never finished originally: 30 min (4 h if their
log has a verdict line); hard deadline 2026-11-24 07:30. Not rerun: stage B (cluster-scale; certified by its logs).
Results: `rerun_1123.md` (after the run).
