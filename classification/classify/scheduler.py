"""Unattended B -> C -> D scheduler for m2box (run from ~/scratch/classify).

One pool of at most SLOTS magma jobs shared by all three stages, priority
C > D > B (short jobs first so results flow while the big strata grind).
  B  stageB/stNNN.m              timeout TIMEOUT['B']
  C  stageC/<name>.m             written by collect_B.py, rerun after every B job ends
  D  stageD/<name>.m, <name>_H.m generated here for every CANDIDATE stage-C verdict
  K  stageK/<name>.m             ditto: stageK_tail.m (A^! Hilbert series (1+t)^D and Frobenius:
                                 else DEAD_DUAL_*; quadratic GB of A^! -> CERTIFIED_REGULAR, else
                                 NOT_PBW) + stageKS_tail.m (Kodaira-Spencer: COMPONENT /
                                 NOT_COMPONENT_TANGENT); status 'KVERDICT|KSVERDICT'
Resumable: finished jobs are appended to state.jsonl; on restart (e.g. after a
reboot, via the @reboot crontab line) anything not recorded there is rerun from
scratch.  Magma jobs already running at startup (e.g. from the old GNU-parallel
runner) are adopted: waited for, and killed at their timeout.
Live summary: status.txt.  Stop: `touch STOP` (running jobs are left alone).
"""
import fcntl, json, os, re, signal, subprocess, sys, time

SLOTS = 14
B_SLOTS = 12           # at most this many stage-B jobs at once
HEAVY_D = False        # queue the heavy _H invariant jobs (185/186 timed out at 1h on 09-26)
MAX_LOAD = 30.0          # don't start new jobs above this 1-min load average (32 cores)
TIMEOUT = {'B': 24 * 3600, 'C': 6 * 3600, 'D': 3600, 'K': 3600}   # 09-28: raised from B 2h / C 1h; 09-29: B 24h
# a timed-out job is retried only if it had < 0.9 * RETRY_BELOW (09-29: the 12h B failures are not retried)
RETRY_BELOW = {'B': 12 * 3600, 'C': 6 * 3600, 'D': 3600, 'K': 3600}
RETRY_TIMEOUTS = True  # rerun jobs that timed out under a shorter timeout than the current one
POLL = 30
HOME = os.path.dirname(os.path.abspath(__file__))
DIRS = {s: os.path.join(HOME, 'stage' + s) for s in 'BCDK'}


def log(msg):
    print(time.strftime('%m-%d %H:%M:%S'), msg, flush=True)


def load_state():
    st = {}
    p = os.path.join(HOME, 'state.jsonl')
    if os.path.exists(p):
        for line in open(p):
            if line.strip():
                r = json.loads(line)
                st[r['job']] = r
    return st


def record(state, job, status, secs):
    r = {'job': job, 'status': status, 'secs': round(secs), 'at': time.strftime('%Y-%m-%d %H:%M')}
    state[job] = r
    with open(os.path.join(HOME, 'state.jsonl'), 'a') as f:
        f.write(json.dumps(r) + '\n')


def read(path):
    try:
        return open(path, errors='replace').read()
    except OSError:
        return ''


def outcome(job):
    """status of a finished job, from its log"""
    stage, name = job.split('/')
    txt = read(os.path.join(DIRS[stage], name + '.log'))
    if stage == 'B':
        return 'done' if re.search(r'^STRATUM \d+ DONE', txt, re.M) else 'error'
    if stage == 'C':
        m = re.search(r'^VERDICT \S+ \S+ \S+ (\S+)', txt, re.M)
        return m.group(1) if m else 'error'
    if stage == 'K':
        m = re.search(r'^KVERDICT \S+ \S+ \S+ (\S+)', txt, re.M)
        m2 = re.search(r'^KSVERDICT \S+ \S+ \S+ (\S+)', txt, re.M)
        return (m.group(1) if m else 'error') + '|' + (m2.group(1) if m2 else 'error')
    return 'done' if 'DDONE' in txt else ('spec_failed' if 'SPEC ' in txt and 'FAILED' in txt else 'error')


def import_joblog(state, stage, running):
    """record results of the old GNU-parallel runs (joblog.tsv) once"""
    p = os.path.join(DIRS[stage], 'joblog.tsv')
    if not os.path.exists(p):
        return
    for line in open(p).readlines()[1:]:
        f = line.rstrip('\n').split('\t')
        m = re.search(r'magma (\S+)\.m', f[8])
        if not m:
            continue
        job = f'{stage}/{m.group(1)}'
        if job in state or job in running:
            continue
        status = 'timeout' if f[7] == '15' else outcome(job)
        record(state, job, status, float(f[3]))


def adopt(running):
    """magma processes of ours already running in a stage directory"""
    out = subprocess.run(['ps', '-u', str(os.getuid()), '-o', 'pid=', '-o', 'ppid=', '-o', 'etimes=', '-o', 'args='],
                         capture_output=True, text=True).stdout
    real = {os.path.realpath(d): s for s, d in DIRS.items()}
    for line in out.splitlines():
        parts = line.split(None, 3)
        if len(parts) < 4:
            continue
        pid, ppid, et, args = parts
        m = re.match(r'\S*magma\.exe (st\S+)\.m', args)
        if not m:
            continue
        # magma.exe's /proc entries are root-owned; the wrapping bash's cwd is readable.
        # Fallback (parent gone): B jobs are stNNN or stNNN_cK, stage-C/D jobs stNNN_combo_comp -> C.
        try:
            s = real.get(os.path.realpath(os.readlink(f'/proc/{ppid}/cwd')))
            if s is None:
                continue          # a magma job of ours elsewhere (e.g. classify_dim3), not this run's
        except OSError:
            s = 'B' if re.fullmatch(r'st\d{3}(_c\d+)?', m.group(1)) else 'C'
        job = f'{s}/{m.group(1)}'
        if job not in running:
            running[job] = {'pid': int(pid), 'proc': None, 'start': time.time() - int(et)}
            log(f'adopted {job} pid {pid} (running {int(et)}s)')


def alive(r):
    if r['proc'] is not None:
        return r['proc'].poll() is None
    try:
        os.kill(r['pid'], 0)
        return True
    except OSError:
        return False


def kill(r):
    try:
        if r['proc'] is not None:
            os.killpg(r['proc'].pid, signal.SIGKILL)
            r['proc'].wait()
        else:
            os.kill(r['pid'], signal.SIGKILL)
    except OSError:
        pass


def collect_B():
    res = subprocess.run([sys.executable, 'collect_B.py'], cwd=HOME, capture_output=True, text=True)
    log('collect_B: ' + (res.stdout.strip().replace('\n', ' | ') or res.stderr.strip()[-300:]))


def make_D_jobs(state):
    tmpl = read(os.path.join(HOME, 'stageC_template.m')).rstrip()
    assert tmpl.endswith('quit;')
    tmpl = tmpl[:-len('quit;')]
    tail = read(os.path.join(HOME, 'stageD_tail.m'))
    ktail = read(os.path.join(HOME, 'stageK_tail.m')).rstrip()
    assert ktail.endswith('quit;')
    ktail = ktail[:-len('quit;')] + read(os.path.join(HOME, 'stageKS_tail.m'))
    for job, r in state.items():
        if not job.startswith('C/') or r['status'] != 'CANDIDATE':
            continue
        name = job[2:]
        kpath = os.path.join(DIRS['K'], name + '.m')
        if os.path.exists(kpath) and os.path.exists(os.path.join(DIRS['D'], name + '_H.m')):
            continue
        src = read(os.path.join(DIRS['C'], name + '.m'))
        head = src.split('// Stage C: one fibre component.')[0]
        if not os.path.exists(kpath):
            open(kpath, 'w').write(head.replace('DoHilbert := true;\n', 'DoHilbert := false;\n') + tmpl + ktail)
        if os.path.exists(os.path.join(DIRS['D'], name + '_H.m')):
            continue
        head = head.replace('DoHilbert := true;\n', '').replace(
            'load "SolvePipeline.m";\n',
            'load "SolvePipeline.m";\nload "superpotential.m";\nload "invariants_lib.m";\nDoHilbert := false;\n', 1)
        for suffix, heavy in (('', 'false'), ('_H', 'true')):
            open(os.path.join(DIRS['D'], name + suffix + '.m'), 'w').write(
                head.replace('DoHilbert := false;\n', f'DoHilbert := false;\nHeavy := {heavy};\n') + tmpl + tail)


def pending(state, running):
    def q(stage):
        p = os.path.join(DIRS[stage], 'queue.txt')
        names = [l.strip()[:-2] for l in open(p) if l.strip()] if os.path.exists(p) else []
        return [f'{stage}/{n}' for n in names]
    dq = sorted(f'D/{f[:-2]}' for f in os.listdir(DIRS['D']) if re.match(r'st\d{3}_.*\.m$', f))
    kq = sorted(f'K/{f[:-2]}' for f in os.listdir(DIRS['K']) if re.match(r'st\d{3}_.*\.m$', f))
    dh = [j for j in dq if j.endswith('_H')]
    dq = [j for j in dq if not j.endswith('_H')]
    if not HEAVY_D:
        dh = []
    def todo(j):
        if j in running:
            return False
        if j not in state:
            return True
        # a timed-out job gets another go if it was given less time than now;
        # not whole-stratum B jobs (their combos are separate jobs; st134-136 held back)
        r = state[j]
        return (RETRY_TIMEOUTS and r['status'] == 'timeout' and r['secs'] < 0.9 * RETRY_BELOW[j[0]]
                and not re.fullmatch(r'B/st\d+', j))
    return [j for j in q('C') + kq + q('B') + dq + dh if todo(j)]


def write_status(state, running, todo):
    from collections import Counter
    lines = [time.strftime('%Y-%m-%d %H:%M:%S') + f'  load {os.getloadavg()[0]:.1f}', '']
    for s in 'BCDK':
        c = Counter(r['status'] for j, r in state.items() if j[0] == s)
        lines.append(f"{s}: finished {sum(c.values())} {dict(c)}  running {sum(j[0] == s for j in running)}"
                     f"  queued {sum(j[0] == s for j in todo)}")
    lines += ['', 'running:'] + [f'  {j}  {int(time.time() - r["start"])}s' for j, r in sorted(running.items())]
    open(os.path.join(HOME, 'status.txt'), 'w').write('\n'.join(lines) + '\n')


def main():
    lock = open(os.path.join(HOME, 'scheduler.lock'), 'w')
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        sys.exit('another scheduler is running')
    os.chdir(HOME)
    state, running = load_state(), {}
    adopt(running)
    for s in 'BC':
        import_joblog(state, s, running)
    collect_B()
    make_D_jobs(state)
    log(f'start: {len(state)} finished, {len(running)} adopted')
    while True:
        changedB = False
        for job, r in list(running.items()):
            el = time.time() - r['start']
            if alive(r):
                if el > TIMEOUT[job[0]]:
                    kill(r)
                    record(state, job, 'timeout', el)
                    log(f'TIMEOUT {job}')
                    del running[job]; changedB |= job[0] == 'B'
                continue
            st = outcome(job)
            record(state, job, st, el)
            log(f'finished {job}: {st} ({int(el)}s)')
            del running[job]; changedB |= job[0] == 'B'
        if changedB:
            collect_B()
        make_D_jobs(state)
        todo = pending(state, running)
        stop = os.path.exists(os.path.join(HOME, 'STOP'))
        nB = sum(j[0] == 'B' for j in running)
        if nB >= B_SLOTS:
            todo = [j for j in todo if j[0] != 'B']
        while todo and not stop and len(running) < SLOTS and os.getloadavg()[0] < MAX_LOAD:
            job = todo.pop(0)
            if job[0] == 'B':
                nB += 1
                if nB >= B_SLOTS:
                    todo = [j for j in todo if j[0] != 'B']
            stage, name = job.split('/')
            with open(os.path.join(DIRS[stage], name + '.log'), 'w') as out:
                # bash stays as parent (two commands, so no exec) -> its cwd identifies the stage on adoption
                p = subprocess.Popen(['bash', '-c', f'nice -n 5 magma {name}.m; exit $?'], cwd=DIRS[stage],
                                     stdin=subprocess.DEVNULL, stdout=out, stderr=subprocess.STDOUT,
                                     start_new_session=True)
            running[job] = {'pid': p.pid, 'proc': p, 'start': time.time()}
            log(f'start {job}')
        write_status(state, running, todo)
        if not running and (not todo or stop):
            log('nothing left to run' if not todo else 'stopped')
            open(os.path.join(HOME, 'ALL_DONE'), 'w').write(time.ctime() + '\n')
            return
        time.sleep(POLL)


if __name__ == '__main__':
    main()
