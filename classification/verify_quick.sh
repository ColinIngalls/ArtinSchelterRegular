#!/bin/bash
# verify_quick.sh (2026-11-22): the independent verifiers of "Koszul AS-regular algebras of dimension four",
# run from a clean checkout of the `classification/` folder.  Needs python3 (+ numpy) and Macaulay2 (M2).
# No Magma.  Total time: about 3 minutes.  Each check prints PASS or FAIL; the script exits 1 if any check fails.
cd "$(dirname "$0")"
ROOT=$(pwd)
OUT=$(mktemp -d)
fail=0
check() {  # check NAME LOGFILE PATTERN : PASS iff PATTERN occurs in LOGFILE
    if grep -q -E "$3" "$2"; then echo "PASS  $1"; else echo "FAIL  $1   (see $2)"; fail=1; fi
}

# 1. Stage A: the 136 strata (Section 4), recomputed and compared with classify/strata.json.
mkdir -p "$OUT/strata" && cp classify/strata.py "$OUT/strata/" && cp classify/*.py "$OUT/strata/" 2>/dev/null
(cd "$OUT/strata" && python3 strata.py > strata.log 2>&1)
python3 -c "import json,sys; a=json.load(open('$OUT/strata/strata.json')); b=json.load(open('classify/strata.json')); print('STRATA', len(a), 'SAME' if a==b else 'DIFFERENT')" > "$OUT/strata.cmp" 2>&1
check "stage A: 136 strata, identical to classify/strata.json" "$OUT/strata.cmp" "^STRATA 136 SAME"

# 2. Lemma 6.1 on all 136 strata (exact over F_p).
python3 classify/check_lemma61.py > "$OUT/lemma61.log" 2>&1
check "Lemma 6.1 on 136 strata" "$OUT/lemma61.log" "strata checked: 136 x 2 points; failures: 0"

# 3. Centraliser blocks (Lemma 10.1.1, repeated eigenvalues of eta).
(cd classify && python3 check_centralizer_blocks.py && python3 check_twogen_centralizer.py) > "$OUT/centr.log" 2>&1
grep -q "blocks not closed under the centraliser in: none" "$OUT/centr.log" && grep -q "not a union of eigenvalue classes: none" "$OUT/centr.log" \
  && grep -q "confined rows are not closed under the centraliser: none" "$OUT/centr.log" && echo "CENTRALISER OK" >> "$OUT/centr.log"
check "centraliser blocks and two-generator condition C_eta-stable" "$OUT/centr.log" "^CENTRALISER OK"

# 4. The four weight sets (Theorem G = Theorem 13.2.1).
python3 classify/check_four_sets.py > "$OUT/four.log" 2>&1
check "every relevant stratum contains one of the four sets" "$OUT/four.log" "containing none of the four sets: none"

# 5. Order-2 obstruction certificates (Section 9): F45, F47, F49, F51 at two points each, plus the control F41.
(cd classify/obcert && for c in F*_s?.cert; do M2 --script verify_cert.m2 "$c"; done) > "$OUT/obcert.log" 2>&1
n=$(grep -c "^VERIFIED" "$OUT/obcert.log"); echo "OBCERT_VERIFIED $n" >> "$OUT/obcert.log"
check "8 obstruction certificates verify" "$OUT/obcert.log" "^OBCERT_VERIFIED 8$"
python3 classify/obcert/torus_check.py > "$OUT/torus.log" 2>&1
n=$(grep -c "ONE_TORUS_ORBIT" "$OUT/torus.log"); echo "TORUS $n" >> "$OUT/torus.log"
check "F45/F47/F49/F51: GL4.F = GL4.q (single torus orbit)" "$OUT/torus.log" "^TORUS 4$"

# 6. Appendix B, from the printed text alone (3 random points mod p per family).
python3 classify/check_appendix_relations.py 3 > "$OUT/appB.log" 2>&1
check "Appendix B: all printed families pass" "$OUT/appB.log" "^families [0-9]+ failing 0"

# 7. The tables of the paper are regenerated from the data.
(cd classify && python3 make_paper_data.py "$OUT/pd" && python3 make_paper_summary.py "$OUT/pd") > "$OUT/pd.log" 2>&1
cp paper_data/README.md "$OUT/pd/" 2>/dev/null
for f in check_appendix_relations_exact.out check_appendix_relations.out check_qp_degeneration.out unclassified_components_ideals.m; do
    [ -e "paper_data/$f" ] && cp "paper_data/$f" "$OUT/pd/"; done
# the only line allowed to differ is the snapshot date in PAPER_DATA.md
if diff -rq -I '^Snapshot \*\*20' "$OUT/pd" paper_data > "$OUT/pd.diff" 2>&1; then echo "PAPER_DATA SAME" >> "$OUT/pd.diff"; fi
check "paper_data/ regenerated identically (except the snapshot date)" "$OUT/pd.diff" "^PAPER_DATA SAME"

# 8. Section 13: the universal bound on minimal orders (dimension 4: 2^5; dimension 3: 3^2).
(cd twist2 && python3 bound.py 4 4 && python3 bound.py 3 3) > "$OUT/bound.log" 2>&1
check "Section 13 bound, dimension 4: max v_2 = 5" "$OUT/bound.log" "p=2: max v_p = 5"
check "Section 13 bound, dimension 3: max v_3 = 2" "$OUT/bound.log" "p=3: max v_p = 2"

# 9. The headline counts of the paper (v55), recounted from the CSV files and compared with summary.json and macros.tex.
python3 audit_counts.py paper_data > "$OUT/audit.log" 2>&1
check "headline counts (91 maximal, 437 families, 345/304 links, 89 cert, 80 domain, ...)" "$OUT/audit.log" "^AUDIT OK$"

echo "logs in $OUT"
exit $fail
