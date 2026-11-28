#!/usr/bin/env python3
"""Build the job list for the 2026-11-23 overnight rerun (m2box, ~/scratch/rerun1123).

Every Magma job X.m that has a shipped log X.log beside it, in the post-stage-B stages, is rerun with the SAME
seed (from the log header) so that the new log can be compared line by line with the shipped one.
Output: jobs.tsv with columns  order  group  relpath  seed  orig_seconds(-1 = no Total time)  cap_seconds
Longest jobs first (minimises the makespan); jobs that never finished originally go last with a short cap.
"""
import glob, os, re, sys

ROOT = os.path.expanduser('~/scratch/classify')
GROUPS = {
    'relcheck': ['relcheck'],
    'K_KS': ['stageK', 'stageRC', 'stageKSp'],
    'U': ['stageU', 'stageUg', 'ug_split', 'final1122/item3/U/stageU'],
    'cert': ['stageR', 'stageNE', 'stageQC', 'stageKM'],
    'final1122': ['final1122/item2/jobs', 'final1122/item2/jobs2', 'final1122/item2/jobs3',
                  'final1122/item2/jobs4', 'final1122/item2/jobs5', 'final1122/item3/gen',
                  'final1122/item3/genjobs', 'final1122/item3/ptjobs', 'final1122/item3/pts',
                  'final1122/item3/pts2', 'final1122/item5/jobs', 'final1122/item5/jobs6',
                  'final1122/item5/ne', 'final1122/item5/negen', 'final1122/item5/skew'],
    'C': ['stageC'],
    'hopf': ['final1122/hopf/jobs'],
}
SKIP = {'SolvePipeline.m', 'param_elim.m'}
seed_re = re.compile(r'\[Seed = (\d+)\]')
time_re = re.compile(r'Total time:\s*([0-9.,]+)')
verdict_re = re.compile(r'VERDICT|CONTAINED|EXACTCHECK|OB2DIMS')

rows, noseed = [], []
for g, dirs in GROUPS.items():
    for d in dirs:
        for m in sorted(glob.glob(os.path.join(ROOT, d, '*.m'))):
            base = os.path.basename(m)
            if base in SKIP or base.endswith('_tail.m'):
                continue
            log = m[:-2] + '.log'
            if not os.path.exists(log):
                continue
            txt = open(log, errors='replace').read()
            s = seed_re.search(txt)
            if not s:
                noseed.append(os.path.relpath(m, ROOT))
                continue
            ts = time_re.findall(txt)
            t = float(ts[-1].replace(',', '')) if ts else -1.0
            if t >= 0:
                cap = int(min(max(3 * t, 600), 12 * 3600))
            else:  # never finished originally: confirm only, short cap
                cap = 4 * 3600 if verdict_re.search(txt) else 1800
            rows.append([g, os.path.relpath(m, ROOT), s.group(1), t, cap])

# finished jobs longest first, then the unfinished ones
rows.sort(key=lambda r: (r[3] < 0, -r[3]))
with open('jobs.tsv', 'w') as f:
    for i, r in enumerate(rows):
        f.write('%d\t%s\t%s\t%s\t%.3f\t%d\n' % (i, r[0], r[1], r[2], r[3], r[4]))
with open('noseed.txt', 'w') as f:
    f.write('\n'.join(noseed) + '\n')
fin = [r for r in rows if r[3] >= 0]
print('jobs', len(rows), 'finished-originally', len(fin), 'cpu_s', round(sum(r[3] for r in fin)),
      'unfinished', len(rows) - len(fin), 'cap_s_unfinished', sum(r[4] for r in rows if r[3] < 0),
      'noseed', len(noseed))
for g in GROUPS:
    print(' ', g, sum(1 for r in rows if r[0] == g))
