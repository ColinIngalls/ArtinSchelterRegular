"""make_gen_d.py J (m2box, ~/scratch/classify): stage C of J with GBQ := Gens (the reduced GB over K never
finishes), method c) (toric, needs a GB) skipped, so that method d) (param_elim.m: birational elimination with
square roots) is tried; + K + R tails (gen/J.d.m) and + K + KS tails (gen/J.d_KS.m)."""
import sys
J = sys.argv[1]
s = open('stageC/%s.m' % J).read()
s = s.replace('GBQ := GroebnerBasis(Q);', 'GBQ := Gens;  // final1122: reduced GB over K does not finish')
old = 'if method eq "NONE" then\n    status, coeffOf, liveList, freeCount, kkCur, leftovers, torsionDi :='
assert old in s
s = s.replace(old, 'if false then  // final1122: method c) skipped (needs a GB)\n    status, coeffOf, liveList, freeCount, kkCur, leftovers, torsionDi :=')
lines = [l for l in s.split('\n')]
while lines and lines[-1].strip() in ('', 'quit;'): lines.pop()
base = '\n'.join(lines) + '\n'
def strip(fn): 
    t = open(fn).read().rstrip('\n').split('\n')
    if t[-1].strip() == 'quit;': t = t[:-1]
    return '\n'.join(t) + '\n'
open('final1122/item3/gen/%s.d.m' % J, 'w').write(base + strip('stageK_tail.m') + open('stageR_tail.m').read())
open('final1122/item3/gen/%s.d_KS.m' % J, 'w').write(base + strip('stageK_tail.m') + open('stageKS_tail.m').read())
print('ok', J)
