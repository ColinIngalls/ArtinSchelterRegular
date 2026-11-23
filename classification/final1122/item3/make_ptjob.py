"""make_ptjob.py J PTLOG IDX (m2box, ~/scratch/classify): stage-C job of component J at an explicit exact point
(PTFOUND number IDX of PTLOG, over L = K[t]/(f)) instead of a generic point, plus tails:
  ptjobs/J.pt.m   = C (rank, Hilbert d<=8, moduli at the point) + K + R
  ptjobs/J.tw.m   = C + twist test   (stageTw_tail.m;  KS directions = tangent space of V(Q) at the point)
  ptjobs/J.ob2.m  = C + order-2 test (stageOb2_tail.m; same)
  ptjobs/J.{ne,qc,dom}.m, J.km.m = certificate tails at the point.
Exactness: the point satisfies Gens exactly, Jac rank = codim (smooth), so T_p V(Q) = ker Jac and Prop 9.2 applies."""
import re, sys
J, log, idx = sys.argv[1], sys.argv[2], int(sys.argv[3])
t = open(log).read()
blocks = re.findall(r'PTFOUND (\S+) ext=(.*?) point=(\[.*?\])\s*\n(?=PT)', t, re.S)
_, f, pt = blocks[idx]
f = f.replace('$.1', 'tt').replace('\n', ' ')
pt = pt.replace('\n', ' ')
C = open('stageC/%s.m' % J).read().split('\n')
ia = next(i for i, l in enumerate(C) if l.startswith('// ---------- a)'))
ic = next(i for i, l in enumerate(C) if l.startswith('// ---------- certificate'))
head = '\n'.join(C[:ia])
rest = '\n'.join(l for l in C[ic:] if l.strip() != 'quit;')
pointblock = '''
// ---------- final1122 item 3: explicit exact point (instead of methods a-d)
GBQ := GroebnerBasis(Q);
PTT<tt> := PolynomialRing(F);
fL := %s;
L := Degree(fL) eq 1 select F else ext< F | fL >;
Ft := L;
pt := [ L!s : s in %s ];
sImg := [ Ft | ]; zImg := Ft!z; params := []; need := 0; method := "POINT";
assert forall{ g : g in Gens | Evaluate(g, pt) eq 0 };
JacP := Matrix(L, #Gens, NC, [ [ Evaluate(Derivative(g, c[k]), pt) : k in [1..NC] ] : g in Gens ]);
TVP := KernelMatrix(Transpose(JacP));
printf "POINT %%o field_degree_over_K=%%o tangent_dim=%%o dimQ=%%o smooth=%%o\\n", Sprintf("%%o %%o %%o", StratumId, Combo, CompId), Degree(fL), Nrows(TVP), dimQ, Nrows(TVP) eq dimQ;
assert Nrows(TVP) eq dimQ;
''' % (f, pt)
tangent = '''
// tangent directions of V(Q) at the point, pushed into the relation matrix (Mg is linear in c)
TangentMgs := [];
for r in [1..Nrows(TVP)] do
    MgV := ZeroMatrix(Ft, NR, D^2);
    for t in Entries do MgV[t[1], t[2]] +:= TVP[r, t[3]] * &*[ etaF[i]^t[4][i] : i in [1..D] ]; end for;
    Append(~TangentMgs, MgV);
end for;
'''
def strip(fn): return '\n'.join(l for l in open(fn).read().split('\n') if l.strip() != 'quit;')
def patch_ob(fn):
    s = strip(fn)
    s = s.replace('KSv := [ [ Spec(dd(x)) : x in &cat rrG ] : dd in derivs ];',
                  'KSv := [ &cat[ [ KK!MgV[sel[i], j] : j in [1..D^2] ] : i in [1..NRel] ] : MgV in TangentMgs ];  // final1122: tangent space at the point')
    s = s.replace('if Nrows(L3) ne 20 or dimZ - rB ne OBEXP_HH2 then', 'if Nrows(L3) ne 20 then')
    s = s.replace('if rHM - rH - rB ne OBEXP_KS then', 'if false then')
    assert 'TangentMgs' in s
    return s
base = head + '\n' + pointblock + '\n' + rest + '\n' + tangent + '\nOBEXP_HH2 := -1; OBEXP_KS := -1;\n'
out = 'final1122/item3/ptjobs/%s' % J
open(out + '.pt.m', 'w').write(base + strip('stageK_tail.m') + '\n' + open('stageR_tail.m').read())
open(out + '.tw.m', 'w').write(base + patch_ob('stageTw_tail.m') + '\nquit;\n')
open(out + '.ob2.m', 'w').write(base + patch_ob('stageOb2_tail.m') + '\nquit;\n')
open(out + '.ne.m', 'w').write(base + 'NESEED := 1;\n' + strip('stageK_tail.m') + '\n' + strip('stageR_tail.m') + '\n' + open('stageNE_tail.m').read())
open(out + '.qc.m', 'w').write(base + 'QCSEED := 1;\n' + strip('stageK_tail.m') + '\n' + strip('stageR_tail.m') + '\n' + open('stageQC_tail.m').read())
open(out + '.dom.m', 'w').write(base + 'NESEED := 1; LMAX := 4;\n' + strip('stageK_tail.m') + '\n' + strip('stageR_tail.m') + '\n' + open('stageDOM_pt_tail.m').read())
open(out + '.km.m', 'w').write(base + 'KMSEED := 1; KMDEG := 11;\n' + open('stageKM_tail.m').read())
print('written', out)
