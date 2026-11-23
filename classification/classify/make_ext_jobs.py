#!/usr/bin/env python3
"""make_ext_jobs.py LOG M PREFIX  (on m2box, in ~/scratch/classify)
Stage-C jobs for components defined only over an extension Q(zeta_M) of the stratum field Q(zeta_N)
(m2b_interp5x.m2 ext pieces: Galois orbits of K-irreducible, not geometrically irreducible components).
LOG = m2b_import_m2.m2 log of <out>.extM<M>.primes made with <out>.extM<M>.mat (GEN lines in z = zeta_M).
PREFIX = an existing stage-C job prefix of the same stratum/combo (e.g. st115_222), used as the template.
Writes stageC/<PREFIX>_x<M>_<i>.m (N := M, E scaled by M/N, CompId "x<M>_<i>", Gens from LOG) and appends the
names to stageC/extra_queue.txt (as split_torsion.py does).  Galois-conjugate pieces: one regular <=> all."""
import glob, os, re, sys
os.chdir(os.path.expanduser('~/scratch/classify'))
log, M, prefix = sys.argv[1], int(sys.argv[2]), sys.argv[3]
tmpl_path = next(f for f in sorted(glob.glob(f'stageC/{prefix}_*.m')) if re.fullmatch(rf'stageC/{prefix}_\d+\.m', f))
tmpl = open(tmpl_path).read()
mN = re.search(r'^N := (\d+); E := \[([^\]]*)\]; P := (.*?); NC := (\d+);$', tmpl, re.M)
N = int(mN.group(1)); E = [int(x) for x in mN.group(2).split(',')]
assert M % N == 0, (M, N)
r = M // N
txt = open(log).read()
gens = {}
for mm in re.finditer(r'^GEN \d+ \[[^\]]*\] (\d+) (.*)$', txt, re.M):
    gens.setdefault(int(mm.group(1)), []).append(mm.group(2).strip())
comps = [int(x) for x in re.findall(r'^COMP \d+ \[[^\]]*\] (\d+) ', txt, re.M)]
extra_path = 'stageC/extra_queue.txt'
extra = [l.strip() for l in open(extra_path)] if os.path.exists(extra_path) else []
for ci in comps:
    name = f'{prefix}_x{M}_{ci}'
    new = tmpl.replace(mN.group(0), f'N := {M}; E := {[e * r for e in E]}; P := {mN.group(3)}; NC := {mN.group(4)};', 1)
    new = re.sub(r'^(StratumId := \d+; Combo := "[^"]*"; CompId := )([^;]+);',
                 lambda mm: f'{mm.group(1)}"x{M}_{ci}";', new, count=1, flags=re.M)
    new = re.sub(r'^Gens := .*$', lambda mm: 'Gens := [ R | ' + ', '.join(gens.get(ci, [])) + ' ];', new, count=1, flags=re.M)
    open(f'stageC/{name}.m', 'w').write(new)
    if name + '.m' not in extra:
        extra.append(name + '.m')
    print(name, f'N={M}', f'{len(gens.get(ci, []))} gens')
open(extra_path, 'w').write('\n'.join(extra) + '\n')
