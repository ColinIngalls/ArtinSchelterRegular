# Exact second-order obstruction certificates for F45, F47, F49, F51 (st086), 2026-11-21

Independent of the Magma pipeline (stageOb_tail.m): everything is recomputed from the six relations in M2 over
K = Q(z), z^4 - z^3 + z^2 - z + 1 = 0 (z = zeta_10).

- `make_input.py`: the point q of each family (`../status_1024/rel_named.txt` relations, parameters p_k set to the
  stage-Ob OBPOINT values of `../status_1024/logs_Ob/`), 2 points per family -> `<F>_s<seed>.in`;
  plus the positive control F41 (st086_21111_1).
- `ob_cert.m2 IN OUT [control]`: computes S3, a basis sigma of its left kernel, the tangent space, a transverse
  phi1, the order-2 system A x = b and a witness y with y A = 0, y b != 0 -> `<F>_s<seed>.cert`.
  `control`: no dimension asserts, reports SOLVABLE / OBSTRUCTED.
- `verify_cert.m2 CERT`: checks a certificate from its own data only (10 checks, see the header).  `verify.log`:
  all 8 certificates VERIFIED (80 ok lines); control F41 SOLVABLE (rank A = rank [A|b] = 396; the obstructed points:
  rank A = 396, rank [A|b] = 397).
- `torus_check.py` (-> `torus_check.out`): each of the four families is a single orbit of the diagonal torus on
  its parameter domain (rank [chi | e] = rank chi = 3), so GL4 . F = GL4 . q for every point q of the family.

Run: `python3 make_input.py; for f in *_s?.in; do M2 --script ob_cert.m2 $f ${f%.in}.cert; done;
for f in *.cert; do M2 --script verify_cert.m2 $f; done` (seconds each).
