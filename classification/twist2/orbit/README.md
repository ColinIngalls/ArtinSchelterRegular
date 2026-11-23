# Open-orbit checks at the twist-minimal witness points (2026-11-21, v22/v23 review, Cor 13.2.8(1))

`cc_orbit_tail.m` is appended to the stage-C job of the witness (`run_orbit.sh J TAG [VALS]`, on m2box in
~/scratch/classify/twistaut/orbit).  The point is the one the witness computation used:
- `seed`: the SetSeed(1) specialisation of cc_lie/param/finaut_tail.m (code copied verbatim), then s = 1 for rank < 4;
- `aut` / `m2`: the explicit values printed by cc_aut_tail.m (AUTSPEC) or used by the M2 script (p_1..p_4).

It computes the rank of the infinitesimal action of C_eta x G_m on omega at the generic point and at the point
(as in the MODULI block of stageC_template.m).  A point orbit dimension equal to fibre_dim (the projective dimension of
the component) means the orbit of the point is open, hence dense, in the irreducible C_eta-stable component.
dim(Aut(A) cap C(eta)) = centraliser_dim - orbit_dim agrees with the independent LIE dimension of the witness logs.

| witness | point(s) | fibre_dim | dim C_eta | orbit at point | generic orbit | dim Aut∩C(eta) (LIE log) |
|---|---|---|---|---|---|---|
| st108_2211_2 [A] | seed | 5 | 6 | 5 | 5 | 1 (1) |
| st104_2211_19 [P*] | seed, aut | 4 | 6 | 4 | 4 | 2 (2) |
| st074_220110_5 [P] | seed (s = 1) | 2 | 4 | 2 | 2 | 2 (2) |
| st077_21111_2 [F] | aut | 3 | 4 | 3 | 3 | 1 (1) |
| st103_1212_4 [F] | aut, seed, m2 | 3 | 4 | 3 | 3 | 1 (1) |
| st106_2211_1-4, st109_2211_7-10 [P*] | seed | 4 | 6 | 4 | 4 | 2 |

All dense=true.  Logs: `logs/*.log` (ORBITPOINT, ORBITCHECK lines).
