# tnf/FAM.m.log -> tnf/FAM.json (same format as cert/FAM.json: coords, rows [(col, coeff)])
import re, sys, json
lab = sys.argv[1]; names = sys.argv[2:]          # coordinate names in order C1, C2, ...
L = open('tnf/%s.m.log' % lab).read().replace('\n', ' ').split('ROW ')[1:]
col = lambda m: 4 * (int(m[1]) - 1) + int(m[3])
rows = []
for chunk in L:
    chunk = chunk.split('TNF')[0].split('Total time')[0].strip()
    parts = [p.strip() for p in chunk.split('|')]
    ent = [(col(parts[0]), '1')]
    for p in parts[1:]:
        mon, c = [x.strip() for x in p.split(':', 1)]
        c = re.sub(r'\bC(\d)\b', lambda m: 'C_' + names[int(m.group(1)) - 1], c)
        c = re.sub(r'\$\.(\d)', lambda m: 'C_' + names[int(m.group(1)) - 1], c)
        ent.append((col(mon), c))
    rows.append(ent)
json.dump(dict(fam=lab, coords=names, rows=rows), open('tnf/%s.json' % lab, 'w'))
for r in rows: print(r)
