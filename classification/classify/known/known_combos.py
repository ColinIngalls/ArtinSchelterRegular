"""known/combos/<known>__<stratum>.m: block-rank combo of every known algebra in a stage-B stratum (for the
known-family saturation of unfinished combos).  Header from strata.json (no candidate components needed);
tail known_combo_tail.m = membership_tail.m up to the c-point, then the ranks of the stage-B blocks of M at it.
usage (m2box ~/scratch/classify): python3 known/known_combos.py [STRATUM ...]  then run the jobs in known/combos/."""
import os, json, sys
HOME = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HOME)
from make_stageB import entries
tail = open(os.path.join(HOME, 'known', 'known_combo_tail.m')).read()
byom = json.load(open(os.path.join(HOME, 'known', 'strata_by_omega.json')))
S = {s['id']: s for s in json.load(open(os.path.join(HOME, 'strata.json')))}
only = {int(a) for a in sys.argv[1:]}
os.makedirs(os.path.join(HOME, 'known', 'combos'), exist_ok=True)
n = 0
for name, v in sorted(byom.items()):
    src = os.path.join(HOME, 'twist', 'out', name + '.m')
    if not os.path.exists(src): continue
    for sid in v['strata']:
        if only and sid not in only: continue
        s = S[sid]; words = [tuple(int(ch) for ch in w) for w in s['words']]
        P = "[" + ",".join(str(p) for p in s['P']) + "]" if s['P'] else "[]"
        ents = ",".join(e.replace('<', '<').replace('>', '>') for e in entries(words))
        blk = (f'KnownName := "{name}"; StId := {sid};\n'
               f"StN := {s['N']}; StE := {s['e']}; StP := {P}; StNC := {s['NC']};\n"
               f"StWords := [{','.join(str(list(w)) for w in words)}];\n"
               f"StEntries := [{ents}];\nNRk := 16;\n"
               'StBlocks := [' + ','.join(f'<{b[0]},{b[1]}>' for b in s['blocks']) + '];\n'
               'StK<zc> := CyclotomicField(StN);\nmS0 := #StP;\n'
               'if mS0 gt 0 then StF := RationalFunctionField(StK, mS0); else StF := StK; end if;\n'
               'StR<[cc]> := PolynomialRing(StF, StNC);\nCands := [* *];\n')
        open(os.path.join(HOME, 'known', 'combos', f'{name}__{sid:03d}.m'), 'w').write(open(src).read() + '\n' + blk + tail)
        n += 1
print(n, 'known-combo jobs')
