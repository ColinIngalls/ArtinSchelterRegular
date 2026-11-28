#!/usr/bin/env python3
"""Compare out_roc/ (stage R rerun with RunOnCertified := true) with the shipped logs, as compare.py does."""
import os, re, sys
R = os.path.expanduser('~/scratch/rerun1123'); C = os.path.expanduser('~/scratch/classify')
banner = re.compile(r'^(Magma V\d|Type \? for help|Loading file )')
timing = re.compile(r'(Total time.*|[Tt]ime[ =:]*[0-9.]+ *s?(ec(ond)?s?)?|[0-9]+(\.[0-9]+)?(E[-+]?[0-9]+)?(s|MB|Mb|GB| seconds| secs)\b|\[\s*[0-9.]+\s*s\s*\]|memory[^,;\n]*)')
verd = re.compile(r'(VERDICT|MODULI|CONTAINED|EXACTCHECK|OB2DIMS|CERTIFIED|COMPONENT)')
def norm(p):
    out = [timing.sub('<T>', l.rstrip()) for l in open(p, errors='replace') if not banner.match(l)]
    while out and out[-1] == '': out.pop()
    return out
import collections; cnt = collections.Counter()
for rel in open(sys.argv[1]).read().split():
    o = norm(os.path.join(C, rel[:-2] + '.log')); n = norm(os.path.join(R, 'out_roc', rel[:-2] + '.log'))
    vo = [l for l in o if verd.search(l)]; vn = [l for l in n if verd.search(l)]
    c = 'IDENTICAL' if o == n else ('SAME_VERDICTS' if vo == vn else 'DIFFERENT')
    cnt[c] += 1; print(rel, c)
    if c == 'DIFFERENT': print('--- shipped\n' + '\n'.join(vo) + '\n+++ roc\n' + '\n'.join(vn))
print(dict(cnt))
