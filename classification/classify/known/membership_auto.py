"""membership_auto.py (m2box, ~/scratch/classify): rerun the known-algebra membership test (make_membership.py +
membership_tail.m) for every (known algebra, stratum) whose stratum is finished and whose candidate set changed.

A pair (K, s) is (re)run when
  - stratum s is DONE in stageB_summary.json,
  - no stage-C or stage-K job of s is still to run (queue.txt / stageK files not in state.jsonl),
  - the candidate signature (the stageK/stNNN_*.m and stageRC/stNNN_*[0-9].m names make_membership.py uses)
    differs from known/membership/K__NNN.sig (missing = never run).
Results: known/membership/K__NNN.log (KRESULT line); summary of all KRESULT lines -> known/membership_summary.txt.
Usage: python3 known/membership_auto.py [--dry]   (membership_loop.sh calls it every 30 min)."""
import glob, json, os, re, subprocess, sys
HOME = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(HOME)
DRY = '--dry' in sys.argv
byom = json.load(open('known/strata_by_omega.json'))
summ = json.load(open('stageB_summary.json'))
done = {}
for l in open('state.jsonl'):
    try: d = json.loads(l)
    except Exception: continue
    done[d['job']] = d['status']
cq = [l.strip()[:-2] for l in open('stageC/queue.txt') if l.strip()] if os.path.exists('stageC/queue.txt') else []

def pending(sid):
    p = 'st%03d_' % sid
    if any(n.startswith(p) and 'C/' + n not in done for n in cq): return True
    return any('K/' + os.path.basename(f)[:-2] not in done for f in glob.glob('stageK/%s*.m' % p))

def signature(sid):
    fs = sorted(glob.glob('stageK/st%03d_*.m' % sid)) + sorted(glob.glob('stageRC/st%03d_*[0-9].m' % sid))
    return '\n'.join(os.path.basename(f) for f in fs)

ran = []
for name, info in sorted(byom.items()):
    if not os.path.exists(os.path.join('twist', 'out', name + '.m')): continue
    for sid in info['strata']:
        st = summ.get(str(sid), {}).get('status')
        if st != 'DONE' or pending(sid): continue
        sig = signature(sid)
        if not sig: continue
        job = 'known/membership/%s__%03d' % (name, sid)
        old = open(job + '.sig').read() if os.path.exists(job + '.sig') else None
        if old == sig and os.path.exists(job + '.log'): continue
        ran.append(job)
        if DRY: continue
        subprocess.run([sys.executable, 'known/make_membership.py', name], capture_output=True)
        if not os.path.exists(job + '.m'): continue
        with open(job + '.log', 'w') as out:
            subprocess.run(['timeout', '2400', 'nice', '-n', '10', 'magma', os.path.basename(job) + '.m'],
                           cwd='known/membership', stdin=subprocess.DEVNULL, stdout=out, stderr=subprocess.STDOUT)
        if 'KRESULT' in open(job + '.log').read():
            open(job + '.sig', 'w').write(sig)
lines = []
for f in sorted(f for f in glob.glob('known/membership/*.log') if not re.search(r'\.\d{4}\.log$', f)):
    lines += [l.strip() for l in open(f) if l.startswith('KRESULT')]
open('known/membership_summary.txt', 'w').write('\n'.join(lines) + '\n')
print(('would run' if DRY else 'ran'), len(ran), ':', ' '.join(os.path.basename(j) for j in ran))
