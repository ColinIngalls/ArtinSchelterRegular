#!/usr/bin/env python3
"""node_driver3.py (= node_driver2.py + resume: a direct node that TIMED OUT in an earlier run (driver.log)
is split again at once instead of being rerun for T seconds).
node_driver.py: mod-p decomposition of a stage-B combo ideal by a tree of coordinate/torus nodes.

For each (p, rootExp): the root node is SPLIT into its torus part (mode torus: all free coordinates
nonzero, gauge slice) and boundary children I + c_Z + c_u (one per free u, deduplicated by zero set);
every child runs `direct` (minimalPrimes) with a timeout; a child that times out is split the same way.
Every component of V(I) is a component of some node piece and every node prime contains I, so the
inclusion-minimal primes over all nodes (m2b_assemble.m2) are the components mod p.
usage: [TORUS_MULT=4] node_driver2.py MAT S0|- OUTDIR TIMEOUT POOL p:k[,p:k...] [maxdepth]
"""
import sys, os, subprocess, threading, queue, time
mat, S0, outdir, T, pool = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
trees = [tuple(map(int, x.split(':'))) for x in sys.argv[6].split(',')]
maxdepth = int(sys.argv[7]) if len(sys.argv) > 7 else 6
TM = int(os.environ.get('TORUS_MULT', '4'))  # torus-node timeout = TM * T
nc = int(open(mat).readline().split()[2])
os.makedirs(outdir, exist_ok=True)
log = open(os.path.join(outdir, 'driver.log'), 'a', buffering=1)
def L(*a): log.write(time.strftime('%m-%d_%H:%M:%S ') + ' '.join(map(str, a)) + '\n')
q = queue.Queue(); lock = threading.Lock()
pending = {t: 0 for t in trees}; files = {t: [] for t in trees}; failed = {t: False for t in trees}
def name(t, Z, F, mode):
    return os.path.join(outdir, 'p%d_r%d_Z%s_F%s_%s.primes' % (t[0], t[1], '-'.join(map(str, Z)) or 'x', '-'.join(map(str, F)) or 'x', mode))
def add(t, Z, F, mode, depth):
    with lock: pending[t] += 1
    q.put((t, Z, F, mode, depth))
seen = {t: set() for t in trees}
import re as _re
prevTO = set()
if os.path.exists(os.path.join(outdir, 'driver.log')):
    for l in open(os.path.join(outdir, 'driver.log')):
        mm = _re.search(r'TIMEOUT \((\d+), (\d+)\) \[([^\]]*)\] \[[^\]]*\] direct', l)
        if mm: prevTO.add(((int(mm.group(1)), int(mm.group(2))), tuple(int(x) for x in mm.group(3).split(',') if x.strip())))
def split(t, Z, F, depth):
    # torus part of the node + plain boundary children I + c_Z + c_u (no saturation: overlapping
    # pieces, but every boundary component with c_u = 0 is a component of V(I + c_Z + c_u));
    # nodes are deduplicated by their zero set within a tree
    add(t, Z, F, 'torus', depth)
    for u in sorted(set(range(nc)) - set(Z)):
        Zc = sorted(Z + [u])
        with lock:
            if frozenset(Zc) in seen[t]: continue
            seen[t].add(frozenset(Zc))
        add(t, Zc, [], 'direct', depth + 1)
def worker():
    while True:
        t, Z, F, mode, depth = q.get()
        out = name(t, Z, F, mode)
        ok = os.path.exists(out) and open(out).read().rstrip().split('\n')[-1].startswith('DONE')
        if not ok and mode == 'direct' and (t, tuple(Z)) in prevTO and depth < maxdepth:
            L('RESPLIT', t, Z, F, mode); split(t, Z, F, depth)
        elif not ok:
            cmd = ['M2', '--script', 'm2b_node.m2', mat, S0, str(t[0]), str(t[1]), ','.join(map(str, Z)) or '-', ','.join(map(str, F)) or '-', mode, out] + os.environ.get('NODE_FLAGS', '').split()
            t0 = time.time()
            try:
                r = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, timeout=(T if mode == 'direct' else TM * T), env=dict(os.environ, GC_NPROCS='1'))
                ok = r.returncode == 0 and os.path.exists(out)
                if not ok:
                    L('ERROR', t, Z, F, mode, r.stderr.decode()[-300:].replace('\n', ' '))
                    with lock: failed[t] = True
            except subprocess.TimeoutExpired:
                L('TIMEOUT', t, Z, F, mode, 'after', int(time.time() - t0), 's')
                if mode == 'direct' and depth < maxdepth: split(t, Z, F, depth)
                else:
                    with lock: failed[t] = True
            if ok: L('done', t, Z, F, mode, int(time.time() - t0), 's', open(out).read().rstrip().split('\n')[-1])
        if ok:
            with lock: files[t].append(out)
        with lock:
            pending[t] -= 1; fin = pending[t] == 0
        if fin: assemble(t)
        q.task_done()
def assemble(t):
    if failed[t]: L('TREE FAILED', t); return
    out = os.path.join(outdir, 'p%d_r%d.primes' % t)
    asm = os.environ.get('ASSEMBLER', 'm2b_assemble.m2')
    extra = [S0, str(t[1])] if asm != 'm2b_assemble.m2' else []
    r = subprocess.run(['M2', '--script', asm, mat, str(t[0]), out] + extra + files[t], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    L('TREE DONE', t, open(out).read().rstrip().split('\n')[-1] if r.returncode == 0 else 'ASSEMBLE ERROR ' + r.stderr.decode()[-300:])
for t in trees: split(t, [], [], 0)
for _ in range(pool): threading.Thread(target=worker, daemon=True).start()
q.join()
L('ALL TREES DONE')
