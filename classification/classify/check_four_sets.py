"""check_four_sets.py (2026-11-21): the direct check in the proof of Theorem 13.2.1 (v22 cites it as closure.py).
Every stratum that has a candidate component or is not COMPLETE (paper_data/strata.csv) has a weight set T
(strata.json) containing, up to S4, one of the four sets of the theorem.  Prints the count (89) and any failure."""
import json, csv, itertools
S = {s['id']: s for s in json.load(open('classify/strata.json'))}
st = {int(r['stratum']): r for r in csv.DictReader(open('paper_data/strata.csv'))}
SETS = [[(1,1,1,1)], [(2,0,1,1),(0,2,1,1)], [(0,1,1,2),(1,2,1,0),(2,0,1,1)], [(0,1,1,2),(1,2,1,0),(3,0,1,0)]]
def contains(T, X):
    T = {tuple(a) for a in T}
    return any(all(tuple(x[p[i]] for i in range(4)) in T for x in X) for p in itertools.permutations(range(4)))
rel = sorted(i for i, r in st.items() if int(r['n_candidates'] or 0) > 0 or r['status'] != 'COMPLETE')
bad = [i for i in rel if not any(contains(S[i]['T'], X) for X in SETS)]
print('strata with a candidate or not COMPLETE: %d; containing none of the four sets: %s' % (len(rel), bad or 'none'))
