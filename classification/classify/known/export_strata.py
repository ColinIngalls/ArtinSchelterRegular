"""Write strata_data.m: Atoms (the 41 dim-4 atoms) and Strata = [ <id, T, N, e, P> ]."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from atoms import ATOMS
here = os.path.dirname(os.path.abspath(__file__))
S = json.load(open(os.path.join(here, '..', 'strata.json')))
seq = lambda v: '[' + ', '.join(map(str, v)) + ']'
with open(os.path.join(here, 'strata_data.m'), 'w') as f:
    f.write('Atoms := [ ' + ', '.join(seq(a) for a in ATOMS) + ' ];\n')
    f.write('Strata := [\n')
    f.write(',\n'.join(f'  <{s["id"]}, {{ {", ".join(seq(t) for t in s["T"])} }}, {s["N"]}, {seq(s["e"])}, '
                       f'[ {", ".join(seq(p) for p in s["P"])} ]>' for s in S))
    f.write('\n];\n')
print(len(S), 'strata')
