"""UBASIS variant (make_stageU_ub.py TARGETS.json UBASIS.json): write stageU/<A>__<B>.ub.m: family A (KS non-component) vs the closure of every candidate component
of a stratum B with fewer atoms (status_0930/closure_targets.json)."""
import os, re, json, math, glob
HOME = os.path.dirname(os.path.abspath(__file__))
tmpl = open(os.path.join(HOME, 'stageC_template.m')).read().rstrip()
assert tmpl.endswith('quit;'); tmpl = tmpl[:-len('quit;')]
tail = open(os.path.join(HOME, 'stageU_tail.m')).read()
import sys
targets = json.load(open(os.path.join(HOME, sys.argv[1])))
UB = json.load(open(os.path.join(HOME, sys.argv[2])))   # {A: 'Magma list of D^2 entries of C, in z_A'}
state = {}
for l in open(os.path.join(HOME, 'state.jsonl')):
    r = json.loads(l); state[r['job']] = r['status']
os.makedirs(os.path.join(HOME, 'stageU'), exist_ok=True)
head = lambda path: open(path).read().split('// Stage C: one fibre component.')[0]
def field(h, name):
    return re.search(r'\b' + name + r' := ([^;]*);', h).group(1)
RC = {'st046_111111_1', 'st056_111111_1', 'st072_2211_1'}   # stage-C timeouts certified via stageRC
n = 0
for A, tg in sorted(targets.items()):
    pA = os.path.join(HOME, 'stageK', A + '.m')
    if not os.path.exists(pA):          # e.g. the stage-C timeouts certified later via stageRC
        pA = os.path.join(HOME, 'stageC', A + '.m')
    hA = head(pA).replace('DoHilbert := true;', 'DoHilbert := false;')
    NA = int(field(hA, 'N'))
    for B in tg:
        if os.path.exists(os.path.join(HOME, 'stageU', f'{A}__{B:03d}.ub.log')):
            continue
        comps = sorted(p for p in glob.glob(os.path.join(HOME, 'stageC', 'st%03d_*.m' % B)) if state.get('C/' + os.path.basename(p)[:-2]) == 'CANDIDATE' or os.path.basename(p)[:-2] in RC)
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
        ub = re.sub(r'\bz\b', f'(z^{f})', UB[A])
        blk += f'UBASIS := Matrix(K, D, D, {ub});\n'
        open(os.path.join(HOME, 'stageU', f'{A}__{B:03d}.ub.m'), 'w').write(h + tmpl + blk + tail)
        n += 1
print(n, 'stage-U jobs')
