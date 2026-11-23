# final1122 item 8: regenerate paper_data

- `make_overrides.py` -> `overrides.json`: the exact final1122 results that change paper_data (component verdicts of the
  8 formerly unclassified components, 4 new families incl. the new maximal F92 = st117_222_2, Ore-degeneration
  certificates, ug_split links, unresolved list, domain certificates of item 5).
- `classify/make_paper_data.py` reads it (FINAL1122 block; F1-F91 keep their labels, new maximal families are appended),
  plus `rel_named_final1122.txt` (named generic relations of F92, relname tool, m2box ~/scratch/classify/relname/F92.*).
- `classify/make_paper_summary.py`: reads `classify/ug_split/*.ugs.log` as exact links; F92's KS source = point.
- `gal096.m`: st096_2211_20/21 are not plain Galois conjugates (sigma_k(P20) != P21 for all k).
- Regenerate: `cd classify && python3 make_paper_data.py ../paper_data && python3 make_paper_summary.py ../paper_data`.
