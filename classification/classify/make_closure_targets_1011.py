"""closure targets for stage U (run on m2box in ~/scratch/classify): for every candidate whose KS verdict is
not COMPONENT, the strata B != A that have candidate components and whose atom set is a proper subset of A's
up to S4 (the rule that reproduces status_0930/closure_targets.json).  KS verdict: KSVERDICT of stageK/<n>.log,
else KSPVERDICT of stageKSp/<n>.s1.log (KS at a random point).  usage: make_closure_targets.py OUT.json"""
import json, re, os, sys, glob
from atoms import PERMS, permute
S = {s['id']: s for s in json.load(open('strata.json'))}
T = {i: {tuple(t) for t in s['T']} for i, s in S.items()}
RC = {"st046_111111_1", "st056_111111_1", "st072_2211_1", "st095_2211_4", "st095_2211_7", "st114_222_14", "st112_222_8g2", "st112_222_10g2"}      # stage-C timeouts certified via stageRC
DUP = {'st091_2211_7g1', 'st091_2211_7g2'}                      # duplicates of st091_2211_7
state = {}
for l in open('state.jsonl'):
    try: r = json.loads(l)
    except ValueError: continue
    state[r['job']] = r['status']
cands = sorted({os.path.basename(f)[:-2] for f in glob.glob('stageK/st*.m')} - DUP | RC)
cand_strata = {int(n[2:5]) for n in cands}
def ks(n):
    for f, pat in (('stageK/%s.log' % n, r'^KSVERDICT \S+ \S+ \S+ (\S+)'), ('stageRC/%s_KS.log' % n, r'^KSVERDICT \S+ \S+ \S+ (\S+)'),
                   ('stageKSp/%s.s1.log' % n, r'^KSPVERDICT \S+ \S+ \S+ (\S+)')):
        if os.path.exists(f):
            m = re.search(pat, open(f, errors='replace').read(), re.M)
            if m: return m.group(1)
    return 'PENDING'
def embeds(b, a):
    return any({tuple(permute(t, g)) for t in T[b]} <= T[a] for g in PERMS)
out, verd = {}, {}
for n in cands:
    v = ks(n); verd[n] = v
    if v in ('COMPONENT', 'PENDING'): continue
    a = int(n[2:5])
    tg = [b for b in sorted(cand_strata) if b != a and len(T[b]) < len(T[a]) and embeds(b, a)]
    if tg: out[n] = tg
json.dump(out, open(sys.argv[1], 'w'), indent=1)
json.dump(verd, open(sys.argv[1].replace('.json', '_ks.json'), 'w'), indent=1)
from collections import Counter
print(len(cands), 'candidates; KS:', Counter(verd.values()), ';', len(out), 'with closure targets')
