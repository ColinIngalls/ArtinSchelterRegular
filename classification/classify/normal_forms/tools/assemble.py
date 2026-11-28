# python3 assemble.py : prt/*.m.log (Magma-printed coefficients) -> 'text' rows in nf_spec.json (maximal_relations format)
import json, re
spec = json.load(open('nf_spec.json'))
def mon(c):
    i, j = (c - 1) // 4 + 1, (c - 1) % 4 + 1
    return 'x%d^2' % i if i == j else 'x%d*x%d' % (i, j)
def simple(c):  # a single product/quotient of factors, no top-level + or -
    d = 0
    for k, ch in enumerate(c):
        if ch == '(': d += 1
        elif ch == ')': d -= 1
        elif ch in '+-' and d == 0 and k > 0: return False
    return True
def term(c, m, first):
    neg = c.startswith('-') and simple(c[1:])
    if neg: c = c[1:]
    body = m if c == '1' else ('%s*%s' % (c, m) if simple(c) else '(%s)*%s' % (c, m))
    if first: return ('-' if neg else '') + body
    return (' - ' if neg else ' + ') + body
for lab, s in spec.items():
    ent = {}
    for l in open('prt/%s.m.log' % lab):
        m = re.match(r'ENT (\d) (\d+) (.*)$', l.rstrip())
        if m: ent.setdefault(int(m.group(1)), []).append((int(m.group(2)), m.group(3).strip()))
    text = []
    for i in sorted(ent):
        e = ent[i]; piv = e[0]; rest = sorted(e[1:])
        text.append(term(piv[1], mon(piv[0]), True) + ''.join(term(c, mon(col), False) for col, c in rest))
    s['text'] = text
    s['uses_r'] = any(re.search(r'\br\b', t) for t in text)
json.dump(spec, open('nf_spec.json', 'w'), indent=1)
for lab in ('F83', 'F92', 'F87', 'F71', 'F35', 'F66'):
    print(lab); print('\n'.join('  ' + t for t in spec[lab]['text']))
