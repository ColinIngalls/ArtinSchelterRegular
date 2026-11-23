"""write stageT/<A>__<B>.m: family A (candidate leaving its stratum under continuous twists,
stageI/test_0930/twists.json) vs every stage-C component of a target stratum B."""
import os, re, json, math, glob
HOME = os.path.dirname(os.path.abspath(__file__))
tmpl = open(os.path.join(HOME, 'stageC_template.m')).read().rstrip()
assert tmpl.endswith('quit;'); tmpl = tmpl[:-len('quit;')]
tail = open(os.path.join(HOME, 'stageT_tail.m')).read()
import sys
tw = json.load(open(os.path.join(HOME, sys.argv[1] if len(sys.argv) > 1 else 'stageI/test_0930/twists.json')))
state = {}
for l in open(os.path.join(HOME, 'state.jsonl')):
    r = json.loads(l); state[r['job']] = r['status']
os.makedirs(os.path.join(HOME, 'stageT'), exist_ok=True)
head = lambda path: open(path).read().split('// Stage C: one fibre component.')[0]
def field(h, name):
    return re.search(r'\b' + name + r' := ([^;]*);', h).group(1)
n = 0
for A, v in sorted(tw.items()):
    if v['atoms_twisted'] == v['atoms']:
        continue
    pA = os.path.join(HOME, 'stageK', A + '.m')
    if not os.path.exists(pA):          # e.g. the stage-C timeouts certified later via stageRC
        pA = os.path.join(HOME, 'stageC', A + '.m')
    hA = head(pA).replace('DoHilbert := true;', 'DoHilbert := false;')
    NA = int(field(hA, 'N'))
    for B in v['twist_target_strata']:
        if os.path.exists(os.path.join(HOME, 'stageT', f'{A}__{B:03d}.log')):
            continue
        comps = sorted(glob.glob(os.path.join(HOME, 'stageC', 'st%03d_*.m' % B)))
        if not comps:
            continue
        hB0 = head(comps[0])
        NB = int(field(hB0, 'N')); L = NA * NB // math.gcd(NA, NB); f = L // NA
        h = re.sub(r'\bN := \d+;', f'N := {L};', hA, count=1)
        EA = [int(x) for x in field(hA, 'E').strip('[] ').split(',')]
        h = re.sub(r'\bE := \[[^\]]*\];', 'E := %s;' % [e * f for e in EA], h, count=1)
        h = re.sub(r'^(Gens := .*)$', lambda m: re.sub(r'\bz\b', f'(z^{f})', m.group(1)), h, count=1, flags=re.M)
        others = []
        for cpath in comps:
            cn = os.path.basename(cpath)[:-2]
            g = field(head(cpath), 'Gens')
            g = re.sub(r'\bc\[', 'cB[', g); g = re.sub(r'\bs(\d+)\b', r'sB\1', g); g = re.sub(r'\bz\b', 'zB', g)
            g = re.sub(r'^\[\s*R\s*\|', '[ RB |', g)   # headers since the zero-ideal fix: [ R | ... ]
            others.append(f'<"{cn}", "{state.get("C/" + cn, "?")}", {g}>')
        blk = (f'// ---- target stratum {B}\nStratumB := {B}; NB := {NB}; EB := {field(hB0, "E")}; PB := {field(hB0, "P")};\n'
               f'NCB := {field(hB0, "NC")}; WordsB := {field(hB0, "Words")};\n'
               'mB0 := #PB;\nif mB0 gt 0 then FB := RationalFunctionField(K, mB0); else FB := K; end if;\n'
               'sB1 := mB0 ge 1 select FB.1 else FB!1; sB2 := mB0 ge 2 select FB.2 else FB!1; sB3 := mB0 ge 3 select FB.3 else FB!1;\n'
               f'RB<[cB]> := PolynomialRing(FB, NCB);\nzB := z^{L // NB};\n'
               'OthersB := [*\n  ' + ',\n  '.join(others) + ' *];\n')
        open(os.path.join(HOME, 'stageT', f'{A}__{B:03d}.m'), 'w').write(h + tmpl + blk + tail)
        n += 1
print(n, 'stage-T jobs')
