"""make_input.py: the exact point q of each st086 obstruction family (seeds 1, 2 of the stage-Ob logs) as a 6x16
coefficient matrix over K = Q(z), z^4 - z^3 + z^2 - z + 1 = 0 (z = primitive 10th root of unity, Magma's
CyclotomicField(10) generator).  Relations: classify/status_1024/rel_named.txt (generic point, parameters p1..p4);
point: OBPOINT vals of classify/status_1024/logs_Ob/<J>.hh2.s<seed>.log.  Writes <F>_s<seed>.in (M2 syntax)."""
import re, os
D = os.path.dirname(os.path.abspath(__file__)) + '/../status_1024/'
CONTROL = {'F41': 'st086_21111_1'}   # positive control (smooth component, KS rank > 0)
FAM = {'F45': 'st086_21111_7', 'F47': 'st086_21111_13', 'F49': 'st086_21111_34', 'F51': 'st086_21111_36'}
rels = {}
for l in open(D + 'rel_named.txt'):
    w = l.split(' ', 5)
    if w[1] == 'RELN': rels.setdefault(w[0], []).append(w[5].strip())
def terms(rel):
    out, depth, cur = [], 0, ''
    for i, ch in enumerate(rel):
        if ch == '(': depth += 1
        if ch == ')': depth -= 1
        if depth == 0 and rel[i:i+3] in (' + ', ' - ') and cur.strip():
            out.append(cur.strip()); cur = '-' if rel[i:i+3] == ' - ' else ''; continue
        if depth == 0 and rel[i-2:i+1] in (' + ', ' - ') and i >= 2: continue
        cur += ch
    out.append(cur.strip())
    res = []
    for t in out:
        t = t.lstrip('+ ').strip()
        m = re.match(r'^(.*?)\*?(x\d)(?:\^2|\*(x\d))$', t)
        a = int(m.group(2)[1]); b = int(m.group(3)[1]) if m.group(3) else a
        c = m.group(1).rstrip('*').strip()
        c = {'': '1', '-': '-1'}.get(c, c)
        res.append((a, b, c))
    return res
def main():
  for F, J in list(FAM.items()) + list(CONTROL.items()):
    for s in ((1,) if F in CONTROL else (1, 2)):
        txt = open(D + 'logs_Ob/%s.%s.s%d.log' % (J, 'ks' if F in CONTROL else 'hh2', s)).read()
        vals = [int(x) for x in re.search(r'OBPOINT \d+ \d+ \d+ vals=\[([^\]]*)\]', txt, re.S).group(1).replace('\n', '').split(',')]
        rows = []
        for rel in rels[F][-6:]:
            row = ['0'] * 16
            for a, b, c in terms(rel):
                for k, v in enumerate(vals, 1): c = re.sub(r'\bp%d\b' % k, '(%d)' % v, c)
                row[4 * (a - 1) + (b - 1)] = '(' + c + ')'
            rows.append('{' + ', '.join(row) + '}')
        with open('%s_s%d.in' % (F, s), 'w') as fh:
            fh.write('-- %s = %s, point p = %s (stage-Ob seed %d)\nfamilyName = "%s_s%d";\npointVals = %s;\nrelRows = {%s};\n'
                     % (F, J, vals, s, F, s, '{' + ','.join(map(str, vals)) + '}', ',\n  '.join(rows)))
  print('ok')
if __name__ == '__main__': main()
