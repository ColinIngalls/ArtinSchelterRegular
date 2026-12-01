# Release certificates v1.0-dim4: Appendix B

The exact checks of Appendix B, rerun for the release from a clean checkout of this repository at tag v1.0-dim4.
Each job was regenerated from the printed text `paper_data/maximal_relations.txt` (by `classify/make_relcheck_exact.py`
and `classify/normal_forms/make_nfcert.py`), and the regenerated jobs were byte-identical to the committed ones. They
were then run with Magma V2.25-7. The output lines are identical to `paper_data/check_appendix_relations_exact.out`
(apart from the timings).

| file | content |
|---|---|
| `EXACTCHECK.out` | the 65 families printed at the generic point: `rankP 6 rankG 6 rankJ 6 OK` for all 65 (jobs `classify/relcheck/F*.m`) |
| `NFCERT.out` | the 26 families printed in normal form: `NFCERT F OK` for all 26 |
| `normal_forms/NFCERT_F<n>.m`, `.log` | the 26 normal-form certificates, one Magma job and its log per family, named by the v55 label |
| `normal_forms/nf_lib.m` | the library the certificates load |

**What an NFCERT certificate proves.** It works over the function field of the family's parameters. There, the
certified generic point A(p) of the family and the printed normal form NF(X) are both put in canonical form: the
eigenbasis of the canonical endomorphism, then the torus normalisation. The certificate then checks four things:
- all torus invariants of the two canonical forms agree identically, so g(p).A(p) = NF(X(p)) for an explicit g(p) in GL4;
- the Jacobian of the printed coordinates X(p) has full rank, so NF is generic on the family;
- every printed `s_j = ...` line holds identically;
- the result is printed as `NFCERT F<n> OK`.

See `classify/normal_forms/README.md` for the construction.

**To rerun one** (Magma):

    cd certificates_v1.0/normal_forms && magma -b NFCERT_F91.m < /dev/null | grep NFCERT

**To rerun the 65 EXACTCHECK jobs:** each `classify/relcheck/F<n>.m` loads `SolvePipeline.m` and `param_elim.m`, so run
it from `classify/stageC`:

    cd classify/stageC && magma -b ../relcheck/F1.m < /dev/null | grep EXACTCHECK

## The 26 normal-form certificates

| certificate | family | result | sha256 (job, first 16) | sha256 (log, first 16) |
|---|---|---|---|---|
| `NFCERT_F23` | st066_21111_11 | `NFCERT F23 OK invariants 10 jacobian 1/1 eta [ true ]` | `167cff202b6d755d` | `46f25e11d35486ef` |
| `NFCERT_F30` | st072_2211_4 | `NFCERT F30 OK invariants 6 jacobian 3/3 eta [ true, true ]` | `174d443876e4de22` | `e7d8eb0ba8537595` |
| `NFCERT_F35` | st076_2211_2 | `NFCERT F35 OK invariants 6 jacobian 1/1 eta [ true ]` | `4bee8da96eb0cc41` | `d493ccbc9ca5b754` |
| `NFCERT_F40` | st080_2211_5 | `NFCERT F40 OK invariants 7 jacobian 1/1 eta [ true ]` | `2dccbdfed84c0228` | `8984a331f2be7d79` |
| `NFCERT_F54` | st087_21111_2 | `NFCERT F54 OK invariants 11 jacobian 1/1 eta none` | `d9eca310e268b35d` | `91d4a79bc6f52e0c` |
| `NFCERT_F55` | st087_21111_3 | `NFCERT F55 OK invariants 12 jacobian 1/1 eta none` | `5e2ff6b71579cac9` | `23046a3228d04ff4` |
| `NFCERT_F60` | st090_2211_6 | `NFCERT F60 OK invariants 8 jacobian 2/2 eta [ true ]` | `2256c7f14de03d85` | `4567528ae31cdc5d` |
| `NFCERT_F61` | st090_2211_10 | `NFCERT F61 OK invariants 7 jacobian 1/1 eta [ true ]` | `f85599da38b798ff` | `10e3ac3ca3db73c1` |
| `NFCERT_F64` | st091_2211_5 | `NFCERT F64 OK invariants 7 jacobian 1/1 eta [ true ]` | `25a78c829aaf12df` | `515064dbef418ecf` |
| `NFCERT_F65` | st091_2211_6 | `NFCERT F65 OK invariants 7 jacobian 1/1 eta [ true ]` | `238358b564eaa264` | `9ef394e4a382c44b` |
| `NFCERT_F66` | st091_2211_7 | `NFCERT F66 OK invariants 7 jacobian 1/1 eta [ true ]` | `5d4ef10696d90c86` | `73693e5f9f4a0383` |
| `NFCERT_F71` | st103_2022_1 | `NFCERT F71 OK invariants 10 jacobian 0/0 eta none` | `945a5c79255f7ae5` | `32aea62792efdbb6` |
| `NFCERT_F72` | st103_2220_15 | `NFCERT F72 OK invariants 10 jacobian 0/0 eta none` | `9d856a3e2a07052c` | `fc4b3572deec71df` |
| `NFCERT_F77` | st108_2211_2 | `NFCERT F77 OK invariants 8 jacobian 0/0 eta none` | `44c058ace1a93369` | `9fba1de1a12a3ec4` |
| `NFCERT_F78` | st108_2211_3 | `NFCERT F78 OK invariants 8 jacobian 0/0 eta none` | `c9997decba04d031` | `d0a60ba07f13f569` |
| `NFCERT_F79` | st108_2211_4 | `NFCERT F79 OK invariants 8 jacobian 0/0 eta none` | `19cc63c158179c40` | `b103cb21b4950565` |
| `NFCERT_F80` | st108_2211_5 | `NFCERT F80 OK invariants 8 jacobian 0/0 eta none` | `f26060134f26f076` | `1f3c986815b49f3a` |
| `NFCERT_F81` | st112_222_1 | `NFCERT F81 OK invariants 9 jacobian 4/4 eta [ true ]` | `9725e22a48741e1b` | `1678e328134bb85c` |
| `NFCERT_F82` | st112_222_6 | `NFCERT F82 OK invariants 8 jacobian 2/2 eta [ true ]` | `656c466cdabd63fc` | `284dffaeb1752d80` |
| `NFCERT_F83` | st112_222_8g1 | `NFCERT F83 OK invariants 14 jacobian 2/2 eta [ true ]` | `e443e427ffebe9dd` | `dd1c8b7926e3bdb2` |
| `NFCERT_F84` | st114_222_5 | `NFCERT F84 OK invariants 8 jacobian 3/3 eta [ true ]` | `ebaff0cf0c5d4ac5` | `f77380a8fb36fbd7` |
| `NFCERT_F85` | st120_222_1 | `NFCERT F85 OK invariants 11 jacobian 3/3 eta none` | `d286cafbf1220931` | `609bd431ddeaad90` |
| `NFCERT_F86` | st120_222_3 | `NFCERT F86 OK invariants 17 jacobian 2/2 eta none` | `125b8e22471d462b` | `a1c5efb44bdc5475` |
| `NFCERT_F87` | st120_222_4 | `NFCERT F87 OK invariants 10 jacobian 1/1 eta none` | `9c48b7b6319e8dfa` | `fc85b94cc21b74bb` |
| `NFCERT_F88` | st120_222_5 | `NFCERT F88 OK invariants 11 jacobian 1/1 eta none` | `8d68836490e494db` | `240a6a30231b7596` |
| `NFCERT_F91` | st117_222_2 | `NFCERT F91 OK invariants 15 jacobian 1/1 eta none` | `7aa26ff06409d743` | `b5b75fb25f556a52` |
