# Reproducing the computations

## Software used

These are the versions with which the logs in this folder were produced. The release checks of 2026-11-30 (tag
v1.0-dim4: `verify_quick.sh` from a clean checkout and the exact Appendix B certificates in `certificates_v1.0/`) used
the versions marked "release check".

| system | version | where | used for |
|---|---|---|---|
| Magma | V2.25-7 | m2box (Scientific Linux 7.7) | stages B–U, the exact Appendix B checks (release check), the normal-form certificates (release check), the bi-Galois test |
| Macaulay2 | 1.26.06 | laptop (Ubuntu 22.04, Linux 6.8) | the verifiers of `verify_quick.sh` (release check), the obstruction certificates |
| Macaulay2 | 1.25.06 | pc211 | stage-B node trees and modular interpolation run there |
| Macaulay2 | 1.25 | Ubuntu 24.04 Apptainer container `m2_noble.sif` on the Alliance clusters fir, nibi, rorqual and trillium | stage B by modular interpolation (M2 route), two-generator test on the prime ideal |
| Python | 3.10.12 with numpy 1.21.5 | laptop | strata, data assembly, independent checks (release check); no other third-party packages |
| Python | 3.9.7 with numpy 1.20.3 | m2box | job generators and the scheduler |

Stage B ran on m2box (Magma) and on the Digital Research Alliance of Canada clusters fir, nibi, rorqual and trillium
(Macaulay2 inside an Ubuntu 24.04 Apptainer container). The longest stage-B runs took days. Their outputs (the prime
ideals) are in `classify/stageB/*.log`, so the later stages can be rerun without rerunning stage B.

## 1. Quick verification (no Magma; about 2 minutes)

    ./verify_quick.sh

Expected output: eleven lines starting with `PASS` and exit code 0. The checks:

| # | check | statement |
|---|---|---|
| 1 | recompute the 136 strata; compare with `classify/strata.json` | Lemma 4.1.2, Prop 4.2.2 |
| 2 | Lemma 6.1 on all strata, plus negative controls | Lemma 6.1 |
| 3 | centraliser blocks; the implemented two-generator condition is C_η-stable (`check_twogen_centralizer.py`) | Lemma 10.1.1 |
| 4 | the four weight sets | Thm G (= Thm 13.2.1) |
| 5 | 8 order-2 obstruction certificates and the single-torus-orbit check | Prop 9.1.1 |
| 6 | Appendix B from the printed text, at 3 random points mod p | Appendix B |
| 7 | regenerate `paper_data/` from the stage data and compare (all files identical except the snapshot date in `PAPER_DATA.md`) | Thm A, Conj B, Thm D, Tables 2–6 and Appendix B |
| 8 | the universal bound in dimensions 3 and 4 | Thm 13.1.2 |
| 9 | `audit_counts.py`: the headline counts recounted from the CSV files (91 maximal, F1..F91 in order, 67 / 60 up to Galois / twist, 437 families, 462 candidate components, 1527 components, 345 closure links / 304 over completed strata, 91 Appendix B lists, 18 needing an adjoined root, 89 certified, 80 domains / 38 skew-polynomial, 87 smooth) and compared with `summary.json` and `tex/macros.tex` | abstract, Thm A, Thm 11.1.1, Tables 2, 4–6 |

## 2. Rerunning a Magma stage

The job generators (`classify/make_stage*.sh`, `*.py`) and the cluster drivers (`classify/m2B/`) were written for the
working directory `~/scratch/classify` on the compute server, and they are kept as they ran. To use them elsewhere:

    mkdir -p ~/scratch && ln -s "$(pwd)/classify" ~/scratch/classify

The verifiers, `make_paper_data.py` and `make_paper_summary.py` use relative paths and need no setup.

Each Magma job is self-contained: one `.m` file whose log sits beside it. A job runs from the directory of its stage,
because it loads `SolvePipeline.m` and `param_elim.m` from `..`. For example:

    cd classify/stageC && magma st045_111111_1.m < /dev/null > st045_111111_1.log

The verdict lines to compare with the shipped logs are listed below (grep for them).

| stage | job files | verdict lines |
|---|---|---|
| C | `classify/stageC/*.m`, `classify/stageRC/*.m` | VERDICT, MODULI |
| K, KS | `classify/stageK/*.m`, `classify/stageRC/*_KS.m`, `classify/stageKSp/*.m` | KVERDICT, KSVERDICT |
| R, NE, QC, KM | `classify/stageR`, `stageNE`, `stageQC`, `stageKM` | RVERDICT, NEVERDICT, QCVERDICT, KMVERDICT |
| U, Ug | `classify/stageU/*.m`, `classify/stageUg/*.m`, `classify/ug_split/*.m` | UCONTAINED, UGCONTAINED |
| Appendix B, exact | `classify/relcheck/F*.m` (written by `make_relcheck_exact.py`; run from the directory named in `classify/relname/relname_list.txt`) | EXACTCHECK |
| bi-Galois test | `final1122/hopf/jobs/*.gl.m` (run from `classify/stageRC`) | GLVERDICT |

Typical times:
- the certificates of Section 9: seconds (Macaulay2);
- a closure test of Section 11.5: minutes;
- a stage-C job: minutes to hours;
- a bi-Galois run to degree 6: 4 minutes to 5 hours (up to 15 GB).

## 3. Regenerating the tables

    cd classify
    python3 make_paper_data.py ../paper_data
    python3 make_paper_summary.py ../paper_data

The inputs:
- `classify/status_1024/` (assembled from the stage logs by `status_table_1024.py`);
- `classify/stageI/run_1024/`;
- `classify/ug_split/`;
- the overrides of the last computations, `final1122/item8/overrides.json`, each of which cites its log in
  `final1122/`.

## What is not reproduced by a short run

- Stage B. The decompositions are certified by the logs (Gröbner bases over Q(ζ_N), primality by the reduction lemma,
  covering certificate). Rerunning them needs cluster time.
- Results labelled "mod p" are screens, not proofs: the bi-Galois test, the KS cross-checks at random points, and
  the covering certificate for the strata of U.
