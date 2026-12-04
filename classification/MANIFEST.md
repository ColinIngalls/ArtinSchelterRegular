# Manifest: statements of the paper → scripts → logs

Paper: C. Ingalls, *A classification of four-dimensional Koszul Artin–Schelter regular algebras whose Nakayama automorphism has distinct eigenvalues* (statement numbering of v55; the arXiv version has the same numbering). All paths are relative to this
folder (`classification/` of the repository ArtinSchelterRegular).

**Field and exactness.** "generic" means a computation over the function field F_t of the generic point of the family,
or over Q(ζ_N) for strata; it is exact. "point" means a computation at an explicit exact point over a number field; it
proves the statement for that point. "mod p" means a screen over a finite field; it is evidence, not proof. The
verifiers in `verify_quick.sh` need only Python and Macaulay2 and run in about 2 minutes (see `REPRODUCE.md`). Every
other entry is a Magma computation whose log is included.

**Software.** Magma V2.25-7; Macaulay2 1.26.06 (verifiers) and 1.25 / 1.25.06 (stage B on the clusters and pc211);
Python 3.10.12 with numpy 1.21.5 (verifiers) and 3.9.7 (job generators). Details per machine are in `REPRODUCE.md`.

**Release v1.0-dim4.** `verify_quick.sh` passes 11/11 on a clean checkout. The 91 exact Appendix B checks were rerun
from the clean checkout: 65 EXACTCHECK, plus 26 NFCERT kept as named certificates in `certificates_v1.0/`. All are OK
and identical to the committed outputs. The paper's labels are those of v55; `labels_v51_v55.csv` maps the v51 labels
to them (old F84 is merged into F83, and old F85–F92 are now F84–F91).

## Strata and support (Sections 4–7)

| statement | script | output / log | field | expected |
|---|---|---|---|---|
| Lemma 4.1.2, Prop 4.2.2: 136 strata, their closed weight sets and branches | `classify/strata.py` | `classify/strata.json` | exact (integers) | verify_quick #1: identical to the committed file |
| Lemma 6.1 on all strata | `classify/check_lemma61.py` | stdout | F_p, p ≡ 1 mod 10080, 2 points per stratum | `failures: 0`, plus 2 negative controls that fail |
| Lemmas 5.1–5.7 (support filters), Thm 6.4 (= Thm E), Cor 6.5: fibre decomposition (stage B) | `classify/make_stageB.py`, `stageB_template.m`, `tg_filter.m`; Macaulay2 route `classify/m2B/cluster/m2b_interp5.m2`, `m2b_import_m2.m2` | `classify/stageB/*.log` (COMP and GEN lines = the prime ideals) | exact over Q(ζ_N); covering certificate modulo primes for the strata of U | per stratum: DONE, or one of the statuses in `paper_data/strata.csv` |

## Candidates, certificates and components (Sections 8–9)

| statement | script | log | field | expected |
|---|---|---|---|---|
| stage C: generic point, rank 6, H_A to degree 8, moduli | `classify/stageC_template.m`, `param_elim.m`, `SolvePipeline.m` | `classify/stageC/*.log`, `classify/stageRC/*.log` (VERDICT, MODULI) | generic | CANDIDATE / DEAD_HILBERT / DEAD_TWO_GENERATOR per component (`paper_data/components.csv`) |
| stage K: H_{A^!} = (1+t)^4, Frobenius, QGB ⇒ Koszul | `classify/stageK_tail.m` | `classify/stageK/*.log` (KVERDICT) | generic | |
| Thm 8.3.1 / Cor 8.3.3 certificates: Ore (Prop 8.4.1), NE, QC, KM, QGB degeneration | `stageR_tail.m`, `stageNE_tail.m`, `stageNE_pt_tail.m`, `stageQC_tail.m`, `stageKM_tail.m` | `classify/stageR`, `stageNE`, `stageQC`, `stageKM` | generic (R); point (NE pt, KM), which suffices by Thm 8.3.1 | `paper_data/families.csv`, column `certificate` |
| Ore degeneration (new certificate, 11-22): st120_222_6, st120_222_48, st117_222_28 | `final1122/item2/stageDOM_pt_tail.m`, `make_dom.sh` | `final1122/item2/jobs3/*.dom.log`, `jobs5/` | point; cross-check in Macaulay2 `final1122/item2/chk/` | `DOM ... CERTIFIED lam=[1,1,0,0]` |
| Prop 9.2 (KS component test) | `classify/stageKS_tail.m`, `stageKSp_tail.m` | `classify/stageK/*.log`, `classify/stageRC/*_KS.log`, `classify/stageKSp/` (KSVERDICT lines) | generic for 81 families; exact point for F83–F86 (`classify/stageKSp/`) and F91 (`final1122/item3/genjobs/st117_222_2.ob2.s{1,2}.log`, OB2DIMS: dim Z 16 = dim B 15 + KS rank 1); F88 via its Galois conjugate F87; F45/F47/F49/F51 by the order-2 obstruction (Prop 9.1.1) | COMPONENT / NOT_COMPONENT_TANGENT |
| §10.1 KS rank vs family dimension (all 462 candidates) | as above; `final1122/item3/genjobs/*.ob2.s*.log` (OB2DIMS) for st095_2211_9, F91 | `final1122/item9/ks_audit.md` | 436 generic, 24 exact point (random integer values), 2 via a Galois conjugate | rank = family dimension, except the 4 obstructed rigid components st086_21111_7/13/34/36 (rank 1, dimension 0) |
| Prop 9.1.1 (order-2 obstruction): F45, F47, F49, F51 | `classify/obcert/ob_cert.m2`, `verify_cert.m2`, `make_input.py`, `torus_check.py` | `classify/obcert/verify.log`, `torus_check.out`; Magma `classify/stageOb2/` | point (2 points per family), exact over Q | verify_quick #5: 8 × VERIFIED, control F41 SOLVABLE, 4 × ONE_TORUS_ORBIT |
| §10.1 centralisers (repeated eigenvalues) | `classify/check_centralizer_blocks.py` | stdout | exact | `blocks not closed ... : none` |
| Lemma 10.1.1: the two-generator condition of Cor 6.5 is C_η-stable | `classify/check_twogen_centralizer.py` | stdout | exact (structural) | 60 strata, 52 non-vacuous pair conditions, all on unions of eigenvalue classes with centraliser-closed rows |

## Families, closure, theorems (Sections 10–12; Thm A, Conj B, Thm D)

| statement | script | log / data | field | expected |
|---|---|---|---|---|
| stage I: isomorphism up to permutation and Galois | `classify/make_stageI.py`, `stageI_tail.m`, `analyse_stageI.py` | `classify/stageI/run_1024/` (`iso_classes.json`) | generic | |
| twists (stage T, Thm E) | `classify/make_stageT.py`, `stageT_tail.m`, `twist_analysis.py`, `stageTw_tail.m` | `classify/stageT/`, `paper_data/twist_classes.csv` | generic | |
| Counting of the torsion-split pieces of st112_222_8 and st112_222_10 | `classify/split_torsion.py`; `classify/normal_forms/f83f84/` | `f83f84/split_ideals.out`, `F84_is_F83_at_minus_u1.out` | generic (ideal equality over Q(i)(u1)) | the pieces g2 are the u1 → −u1 images of the pieces g1 (chart u1, s = u1²): **one component each**, counted through st112_222_8g1 (= F83) and st112_222_10g1; 8g2/10g2 are not counted (`MERGED` in `make_paper_data.py`) |
| Lemmas 11.5.2, 11.5.3: closure links (stage U, Ug; split pieces) | `classify/make_stageU.py`, `make_stageU_ub2.py`, `stageU_tail.m`, `stageUg_tail.m`, `classify/ug_split/` | `classify/stageU/*.log`, `stageUg/`, `ug_split/*.ugs.log` (UCONTAINED / UGCONTAINED lines) | generic | 345 linked families (`paper_data/summary.json`, `closure_links`; 304 over complete strata, `NumClosureExact`) |
| the 8 formerly unclassified components (11-22) | `final1122/item3/` (`geom/gen2gen.m2`: two-generator test on the prime ideal; `make_gen.sh`, `spec_block.m`) | `final1122/item3/**.log`, `geom/gen2gen_all.out` | generic (exact on the prime ideal) | 4 dead, 3 candidates up to twist, 1 new maximal (F91) |
| Thm A, Conj B, Thm D(a)–(c), Thm 11.1.1, Tables 2–5, "unresolved" | `classify/status_table_1024.py` → `status_1024/`; overrides `final1122/item8/overrides.json`; `classify/make_paper_data.py`, `make_paper_summary.py` | `paper_data/` (CSV, `summary.json`, `tex/macros.tex`, `PAPER_DATA.md`) | — | verify_quick #7: regenerated identically (except the snapshot date) |
| Thm D(c): general members are domains | `final1122/item5/stageDOM_gen_tail.m`, `stageNEgen_tail.m`; `classify/check_qp_degeneration.py` | `final1122/item5/domgen_summary.json`, `jobs/`, `negen/`, `skew/` | generic | 80 of the maximal families (`paper_data/maximal_families.csv`, column `domain`; F91 and the skew-polynomial weights of F60, F81, F84 from `classify/normal_forms/battery/`); per family: weights or basis change, Ore structure, base certificate, field in `final1122/item9/domain_certificates.md` |
| §8.7: DOM certificates at a point (st120_222_6, st120_222_48, st117_222_28) | `final1122/item2/stageDOM_pt_tail.m` | `final1122/item2/jobs3/`, `jobs5/` (DOMVERDICT); listed separately in `final1122/item9/domain_certificates.md` | exact point | `NOETHERIAN_DOMAIN_BY_ORE_DEGENERATION lam=[1,1,0,0]` |
| Lemma 8.6.1 input: stage K at the generic point for the NE and DOM families and the §13 witness families | `classify/stageK_tail.m` | `final1122/item9/stageK_generic_NE_DOM.txt` (65 components, with their logs) | generic | dual Hilbert `[1,4,6,4,1,0]`, Frobenius passed (KVERDICT NOT_PBW) for all 65 |
| Thm G (= Thm 13.2.1): the four weight sets | `classify/check_four_sets.py` | stdout | exact | `containing none of the four sets: none` |
| §8.10: bi-Galois test [HNVVW] on the undetermined families | `final1122/hopf/glmef_lib.m`, `stageGL_tail.m`, `make_gl.sh` | `final1122/hopf/jobs/*.gl.log` (GLVERDICT) | mod p (screen) at an exact point | no 1 in the GB up to degree 6; per run: field, point, cutoff, #GB, time, status in `final1122/item9/bigalois_tests.md` |

## Section 13 and Appendix B

| statement | script | log / data | field | expected |
|---|---|---|---|---|
| Thm 13.1.2 bound; dimension 5 | `twist2/bound.py n d`, `twist2/bound5.py` | `twist2/bound5.out` | exact | dimension 4: 2^5, dimension 3: 3^2 (verify_quick #8); dimension 5: v_5 = 3 (about 5 min) |
| Thm 13.2.1, Cor 13.2.4, 13.2.8, Table 8: minimal orders, witnesses | `twist2/cc_*.py`, `cc_*_tail.m` | `twist2/WITNESS_MANIFEST.md`, `twist2/*.json`, `twist2/domain/*.wit3.log` | exact | |
| Appendix B: printed relations = certified generic relation space | `classify/make_relcheck_exact.py` (Magma) | `classify/relcheck/F*.log` (EXACTCHECK), `paper_data/check_appendix_relations_exact.out`, release rerun `certificates_v1.0/EXACTCHECK.out` | generic | `rankP 6 rankG 6 rankJ 6 OK` for the 65 families printed at the generic point |
| Appendix B: the 26 normal forms are isomorphic to the generic point and generic on the family | `classify/normal_forms/make_nfcert.py` (Magma), from `normal_forms/generic_relations.txt` + the printed text | `classify/normal_forms/cert/F*.m.log`, `normal_forms/nfcert.out`, release copies `certificates_v1.0/normal_forms/NFCERT_F*.{m,log}`, NFCERT lines of `paper_data/check_appendix_relations_exact.out` | generic (function field) | `NFCERT F OK`: all torus invariants of the canonical forms equal, Jacobian rank = family dim, `s_j = ...` lines identical |
| Appendix B, independently of the pipeline | `classify/check_appendix_relations.py` | `paper_data/check_appendix_relations.out` | F_p, 3 random points | verify_quick #6: `families 91 failing 0` |
