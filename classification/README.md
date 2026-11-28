# classification: Koszul AS-regular algebras of dimension four

Code, logs and data for C. Ingalls, *Koszul AS-regular algebras of dimension four*.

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

Results are exact unless labelled "mod p" (a screen) or "point" (proved at an explicit point); `MANIFEST.md` says
which. Families are named `stNNN_COMBO_k` (stratum, rank combination, component); the paper's labels F1–F91 are in
`paper_data/maximal_families.csv`.

Code: MIT licence. Data and logs: CC BY 4.0 (see the repository root).
