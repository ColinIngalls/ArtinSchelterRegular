# python3 mkbat.py FAM KIND -> battery/FAM_KIND.m : header (normal form at the generic point over Ft = K(coords))
#   + stageK_tail + stageR_tail + (KIND=dom: LMAX 3 + stageDOM_gen_tail | KIND=qc: QCSEED + stageQC_tail)
import json, sys
lab, kind = sys.argv[1], sys.argv[2]
import os
if os.path.exists('cert/%s.json' % lab):
    js = json.load(open('cert/%s.json' % lab)); field = '\n'.join(open('fresh/%s.m' % lab).read().split('\n')[:3])
else:
    js = json.load(open('tnf/%s.json' % lab)); field = '\n'.join(open('tnf/%s.m' % lab).read().split('\n')[:2])
    if not js['coords']: js['coords'] = ['dummy']
co = js['coords']
h = field + '\nQ := K;\n'
h += 'Ft := RationalFunctionField(Q, %d); AssignNames(~Ft, %s);\n' % (len(co), json.dumps(co))
h += ''.join('C_%s := Ft.%d; ' % (c, i + 1) for i, c in enumerate(co)) + '\nz := Ft!z;\n'
h += 'D := 4; NRel := 6; t0 := Realtime(); label := "%sNF"; LamMax := 3;\nidx := func< i, j | 4*(i-1) + j >;\nMg := ZeroMatrix(Ft, 6, 16);\n' % lab
for i, ent in enumerate(js['rows']):
    for col, c in ent: h += 'Mg[%d, %d] := Ft!(%s);\n' % (i + 1, col, c)
h += 'Mg := EchelonForm(Mg); assert Rank(Mg) eq 6;\n'
h += ('LMAX := 3;\n' if kind == 'dom' else 'QCSEED := 1;\n')
open('battery/%s_%s.hdr' % (lab, kind), 'w').write(h)
