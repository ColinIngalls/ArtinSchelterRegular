# classification: Koszul AS-regular algebras of dimension four

Code, logs and data for C. Ingalls, *A classification of four-dimensional Koszul Artin–Schelter regular algebras whose Nakayama automorphism has distinct eigenvalues*.

| file or folder | contents |
|---|---|
| `MANIFEST.md` | each statement of the paper → script → log → field → expected result |
| `REPRODUCE.md` | software versions, the quick verification, how to rerun a stage |
| `verify_quick.sh` | the independent verifiers (Python + Macaulay2, about 2 minutes) |
| `classify/` | the pipeline (stages A–U): code, job files and logs of every stage |
| `classify/status_1024/` | the stage results as assembled for the paper |
| `classify/obcert/` | order-2 obstruction certificates and their Macaulay2 verifier |
| `paper_data/` | the data of the paper: CSV tables, `summary.json`, LaTeX fragments, `maximal_relations.txt` (Appendix B) |
| `final1122/` | the last computations: 8 formerly unclassified components, Ore-degeneration certificates, domain certificates, split-piece audit, bi-Galois test |
| `twist2/` | Section 13: minimal orders of the Nakayama automorphism up to twist |
| `certificates_v1.0/` | the exact Appendix B checks rerun for the release: 65 EXACTCHECK lines and the 26 named normal-form certificates `NFCERT_F<n>` |
| `labels_v51_v55.csv` | map from the labels of paper v51 (92 maximal) to the final labels F1–F91 |
| `audit_counts.py` | recounts the headline numbers of the paper from the CSV files (check 9 of `verify_quick.sh`) |

Results are exact unless labelled "mod p" (a screen) or "point" (proved at an explicit point); `MANIFEST.md` says
which. Families are named `stNNN_COMBO_k` (stratum, rank combination, component); the paper's labels F1–F91 are in
`paper_data/maximal_families.csv`.

Version: v1.0-dim4 (the version cited by the paper).

Code: MIT licence. Data and logs: CC BY 4.0 (see the repository root).
