#!/bin/bash
# make_U.sh (m2box, ~/scratch/classify): stage U (plain) and U_ub2 jobs for the 3 new certified families of item 3,
# written to final1122/item3/U/stageU/ by copies of make_stageU.py / make_stageU_ub2.py whose stage-C template is patched
# like make_gen.sh: method a) forced to the coordinate set of the generic point, GBQ := Gens (the reduced GB hangs).
cd ~/scratch/classify; D=final1122/item3/U; mkdir -p $D/stageU
python3 - <<'PY'
import re
FORCE = {'st095_2211_9': '[1,2,5,6,11,12]', 'st096_2211_20': '[2,3,7,13,15]', 'st096_2211_21': '[3,4,12,14,15]'}
for src, dst in (('make_stageU.py', 'mkU.py'), ('make_stageU_ub2.py', 'mkUb2.py')):
    s = open(src).read()
    s = s.replace("HOME = os.path.dirname(os.path.abspath(__file__))", "HOME = '/home/cingalls/scratch/classify'; OUTD = HOME + '/final1122/item3/U'")
    s = s.replace("os.makedirs(os.path.join(HOME, 'stageU'), exist_ok=True)", "os.makedirs(os.path.join(OUTD, 'stageU'), exist_ok=True)")
    s = re.sub(r"os\.path\.join\(HOME, 'stageU', f'", "os.path.join(OUTD, 'stageU', f'", s)
    # patch the template per family A just before writing
    s = s.replace("for A, tg in sorted(targets.items()):", "tmpl0 = tmpl\nfor A, tg in sorted(targets.items()):\n    tmpl = patchT(tmpl0, A)", 1)
    s = s.replace("n = 0\n", '''FORCE = %r
def patchT(t, A):
    L = t.split('\\n'); out = []; skip = 0; done = False
    for l in L:
        if skip: skip -= 1; continue
        if l == 'U := [];' and not done:
            out.append('U := %%s;  // final1122 item 3: forced' %% FORCE[A]); skip = 3; done = True; continue
        out.append(l)
    t = '\\n'.join(out)
    assert done and t.count('GBQ := GroebnerBasis(Q);') == 1
    return t.replace('GBQ := GroebnerBasis(Q);', 'GBQ := Gens;  // final1122')
n = 0
''' % FORCE, 1)
    open('final1122/item3/U/' + dst, 'w').write(s)
PY
python3 $D/mkU.py final1122/item3/U/targets.json
python3 $D/mkUb2.py final1122/item3/U/targets.json final1122/item3/U/hk.json
cp -n stageU/SolvePipeline.m stageU/param_elim.m $D/stageU/ 2>/dev/null
ls $D/stageU | grep -c "\.m$"; grep -c "forced" $D/stageU/st095_2211_9__001.m
