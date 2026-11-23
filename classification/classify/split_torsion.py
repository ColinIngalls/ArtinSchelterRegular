#!/usr/bin/env python3
"""split_torsion.py name [name ...]  (on m2box, in ~/scratch/classify)

For stage-C components that ended NO_POINT because the toric solve met torsion (prime over
Q(zeta_N)(s) but not geometrically irreducible), run split_torsion_tail.m: extend the field to
Q(zeta_N2) with s = t^Ls as the Smith form requires, decompose there, and write one new stage-C job
per piece: stageC/<name>g<i>.m (same template; N/E/P line, CompId and Gens replaced), listed in
stageC/extra_queue.txt so collect_B keeps them in the scheduler's C queue. Pieces are Galois
conjugates: one regular <=> all regular; for counting, <name> = #pieces families over C.
Log: split_torsion/<name>.out."""
import os, re, subprocess, sys

os.chdir(os.path.expanduser('~/scratch/classify'))
os.makedirs('split_torsion', exist_ok=True)
tail = open('split_torsion_tail.m').read()
extra_path = 'stageC/extra_queue.txt'
extra = [l.strip() for l in open(extra_path)] if os.path.exists(extra_path) else []
for name in sys.argv[1:]:
    job = open(f'stageC/{name}.m').read()
    lines = job.split('\n')
    gi = next(i for i, l in enumerate(lines) if l.startswith('Gens :='))
    script = '\n'.join(l for l in lines[:gi + 1] if not l.startswith('load ')) + '\n' + tail
    open(f'split_torsion/{name}_split.m', 'w').write(script)
    out = subprocess.run(['timeout', '3600', 'magma', '-b', f'{name}_split.m'], cwd='split_torsion',
                         stdin=subprocess.DEVNULL, capture_output=True, text=True).stdout
    open(f'split_torsion/{name}.out', 'w').write(out)
    m = re.search(r'^SPLIT .*$', out, re.M)
    print(m.group(0) if m else f'{name}: no SPLIT line (see split_torsion/{name}.out)')
    if not m or 'pieces=' not in m.group(0):
        continue
    for blk in re.findall(r'^PIECE (\d+)\nHDR (.*?)\nGENS (.*?)$', out, re.M | re.S):
        i, hdr, gens = blk
        hdr = ' '.join(hdr.split())
        gens = gens.replace('c2[', 'c[')
        new = re.sub(r'^N := .*$', hdr, job, count=1, flags=re.M)
        new = re.sub(r'^(StratumId := \d+; Combo := "[^"]*"; CompId := )(\d+);',
                     lambda mm: f'{mm.group(1)}"{mm.group(2)}g{i}";', new, count=1, flags=re.M)
        new = re.sub(r'^Gens := .*$', lambda mm: f'Gens := {gens};', new, count=1, flags=re.M)
        nn = f'{name}g{i}'
        open(f'stageC/{nn}.m', 'w').write(new)
        if nn + '.m' not in extra:
            extra.append(nn + '.m')
        print(f'  wrote stageC/{nn}.m')
open(extra_path, 'w').write('\n'.join(extra) + '\n')
