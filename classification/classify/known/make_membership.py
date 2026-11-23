"""known/membership/<known>__<stratum>.m for every known algebra and each stratum of compare.json
that has candidate components (stageK jobs + stageRC)."""
import os, re, json, glob
HOME = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
tail = open(os.path.join(HOME, 'known', 'membership_tail.m')).read()
known = json.load(open(os.path.join(HOME, 'known', 'compare.json')))['known']
# strata from the omega-derived eta (rotation convention = the pipeline's), not Bhatoy's mu
byom = json.load(open(os.path.join(HOME, 'known', 'strata_by_omega.json')))
for k in known: k['strata'] = byom[k['name']]['strata']
os.makedirs(os.path.join(HOME, 'known', 'membership'), exist_ok=True)
head = lambda p: open(p).read().split('// Stage C: one fibre component.')[0]
field = lambda h, nm: re.search(r'\b' + nm + r' := ([^;]*);', h).group(1)
import sys
ALLC = 'all' in sys.argv[1:]      # test against every stage-C component (dead ones too)
ONLY = [a for a in sys.argv[1:] if a != 'all']
n = 0
for k in known:
    src = os.path.join(HOME, 'twist', 'out', k['name'] + '.m')
    if not os.path.exists(src) or (ONLY and k['name'] not in ONLY): continue
    for sid in k['strata']:
        paths = sorted(glob.glob(os.path.join(HOME, 'stageC' if ALLC else 'stageK', 'st%03d_*.m' % sid))) + \
                sorted(glob.glob(os.path.join(HOME, 'stageRC', 'st%03d_*[0-9].m' % sid)))
        if not paths: continue
        h0 = head(paths[0]); cands = []
        for p in paths:
            g = field(head(p), 'Gens')
            g = re.sub(r'^\[\s*R\s*\|', '[ StR |', g.strip()); g = re.sub(r'\bc\[', 'cc[', g); g = re.sub(r'\bs(\d+)\b', r'ss\1', g); g = re.sub(r'\bz\b', 'zc', g)
            cands.append(f'<"{os.path.basename(p)[:-2]}", {g}>')
        blk = (f'KnownName := "{k["name"]}"; StId := {sid};\n'
               f'StN := {field(h0, "N")}; StE := {field(h0, "E")}; StP := {field(h0, "P")}; StNC := {field(h0, "NC")};\n'
               f'StWords := {field(h0, "Words")};\n'
               'StK<zc> := CyclotomicField(StN);\nmS0 := #StP;\n'
               'if mS0 gt 0 then StF := RationalFunctionField(StK, mS0); else StF := StK; end if;\n'
               'ss1 := mS0 ge 1 select StF.1 else StF!1; ss2 := mS0 ge 2 select StF.2 else StF!1; ss3 := mS0 ge 3 select StF.3 else StF!1;\n'
               'StR<[cc]> := PolynomialRing(StF, StNC);\n'
               'Cands := [*\n  ' + ',\n  '.join(cands) + ' *];\n')
        open(os.path.join(HOME, 'known', 'membership', f'{k["name"]}__{sid:03d}' + ('_all' if ALLC else '') + '.m'), 'w').write(
            open(src).read() + '\n' + blk + tail)
        n += 1
print(n, 'membership jobs')
