#!/usr/bin/env python3
"""Compare the rerun logs (~/scratch/rerun1123/out) with the shipped ones (~/scratch/classify).

Per job:
  IDENTICAL      same text after removing the banner and timing/memory figures
  SAME_VERDICTS  text differs, but the verdict lines (VERDICT, MODULI, CONTAINED, EXACTCHECK, OB2DIMS, ...) agree
  DIFFERENT      the verdict lines differ (listed in compare_diff.txt)
  TIMEOUT / RCn / SKIPPED_DEADLINE / NOT_RUN  from results.tsv
Writes compare.tsv, compare_summary.txt, compare_diff.txt.
"""
import os, re, sys, collections

R = os.path.expanduser('~/scratch/rerun1123')
C = os.path.expanduser('~/scratch/classify')

banner = re.compile(r'^(Magma V\d|Type \? for help|Loading file )')
timing = re.compile(r'(Total time.*|[Tt]ime[ =:]*[0-9.]+ *s?(ec(ond)?s?)?|[0-9]+(\.[0-9]+)?(E[-+]?[0-9]+)?(s|MB|Mb|GB| seconds| secs)\b|\[\s*[0-9.]+\s*s\s*\]|memory[^,;\n]*)')
verd = re.compile(r'(VERDICT|MODULI|CONTAINED|EXACTCHECK|OB2DIMS|CERTIFIED|COMPONENT)')


def norm(path):
    out = []
    for line in open(path, errors='replace'):
        if banner.match(line):
            continue
        line = timing.sub('<T>', line.rstrip())
        out.append(line)
    while out and out[-1] == '':
        out.pop()
    return out


def verdicts(lines):
    return [l for l in lines if verd.search(l)]


jobs = {}
for l in open(os.path.join(R, 'jobs.tsv')):
    o, g, rel, seed, orig, cap = l.rstrip('\n').split('\t')
    jobs[rel] = dict(group=g, orig=float(orig))
res = {}
for l in open(os.path.join(R, 'results.tsv')):
    f = l.rstrip('\n').split('\t')
    if len(f) >= 6:
        res[f[2]] = (f[3], float(f[4]))   # last line wins

rows, diffs = [], []
for rel, j in jobs.items():
    if rel not in res:
        rows.append((rel, j['group'], 'NOT_RUN', '', j['orig']))
        continue
    st, el = res[rel]
    old = norm(os.path.join(C, rel[:-2] + '.log'))
    newp = os.path.join(R, 'out', rel[:-2] + '.log')
    new = norm(newp) if os.path.exists(newp) else []
    vo, vn = verdicts(old), verdicts(new)
    if st != 'OK':
        # an originally unfinished job that again does not finish, with the same partial verdicts, agrees
        cmp = 'SAME_PARTIAL' if vn == vo[:len(vn)] and j['orig'] < 0 else 'INCOMPLETE'
        rows.append((rel, j['group'], st + '/' + cmp, el, j['orig']))
        continue
    if old == new:
        c = 'IDENTICAL'
    elif vo == vn:
        c = 'SAME_VERDICTS'
    else:
        c = 'DIFFERENT'
        diffs.append('### %s\n--- shipped\n%s\n+++ rerun\n%s\n' % (rel, '\n'.join(vo), '\n'.join(vn)))
    rows.append((rel, j['group'], c, el, j['orig']))

with open(os.path.join(R, 'compare.tsv'), 'w') as f:
    for r in sorted(rows):
        f.write('\t'.join(map(str, r)) + '\n')
with open(os.path.join(R, 'compare_diff.txt'), 'w') as f:
    f.write('\n'.join(diffs))
cnt = collections.Counter((r[1], r[2]) for r in rows)
tot = collections.Counter(r[2] for r in rows)
lines = ['%-10s %-28s %5d' % (g, c, n) for (g, c), n in sorted(cnt.items())]
lines += ['', 'TOTAL'] + ['%-28s %5d' % kv for kv in sorted(tot.items())]
open(os.path.join(R, 'compare_summary.txt'), 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
