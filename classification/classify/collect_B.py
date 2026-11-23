"""Parse stage-B logs.  For each kept component: the c_k in Q vanish on all of
it -> rerun the monomial cascade (L1), Caines (L2) and the per-block term-rank
test (must be >= r_i).  Survivors become stage-C jobs.  Also writes
stageB_summary.json (per stratum: status, combos done, components).
A timed-out stratum's per-combo reruns (stNNN_cK.log) are merged into it."""
import json, re, os, glob
from atoms import delta_terms, monomial_graph, min_degree_ok, ROW, COL, outer_of, mid_of
from make_stageB import entries, dim_header

HERE = os.path.dirname(os.path.abspath(__file__))


def domino_words(words):
    live = set(words)
    while True:
        by = {}
        for w in live:
            for u in delta_terms(w):
                by.setdefault(outer_of(u), []).append(w)
        kill = {ws[0] for ws in by.values() if len(ws) == 1}
        if not kill:
            return live
        live -= kill


def term_rank(entries):
    adj = {}
    for r, c in entries:
        adj.setdefault(r, set()).add(c)
    match = {}

    def aug(r, seen):
        for c in adj[r]:
            if c in seen:
                continue
            seen.add(c)
            if c not in match or aug(match[c], seen):
                match[c] = r
                return True
        return False
    return sum(aug(r, set()) for r in adj)


def main():
    strata = {s['id']: s for s in json.load(open('strata.json'))}
    header = open(os.path.join(HERE, 'stageC_header.m')).read()
    tmpl = open(os.path.join(HERE, 'stageC_template.m')).read()
    os.makedirs('stageC', exist_ok=True)
    summary, jobs = {}, []
    for sid, s in strata.items():
        f = f'stageB/st{sid:03d}.log'
        txt = open(f).read() if os.path.exists(f) else ''
        done = f'STRATUM {sid} DONE' in txt
        m0 = re.search(r'combos=(\d+)', txt)
        ncombos = int(m0.group(1)) if m0 else None
        # per-combo reruns of a timed-out stratum (make_stageB_combos.py)
        split = sorted(glob.glob(f'stageB/st{sid:03d}_c*.m'))
        if split and not done:
            logs = [open(g[:-2] + '.log').read() if os.path.exists(g[:-2] + '.log') else '' for g in split]
            done = all(f'STRATUM {sid} DONE' in l for l in logs)
            if ncombos is None:
                ncombos = len(split)
            txt = '\n'.join([txt] + logs)
        combos_done = len(re.findall(r'^COMBO ', txt, re.M))
        words = [tuple(int(ch) for ch in w) for w in s['words']]
        entries_by_k = {}
        for k, w in enumerate(words, 1):
            for u, e in delta_terms(w).items():
                entries_by_k.setdefault(k, []).append((ROW[outer_of(u)], COL[mid_of(u)]))
        comps = []
        gens = {}
        for mm in re.finditer(r'^GEN \d+ (\[[^\]]*\]) (\d+) (.*)$', txt, re.M):
            gens.setdefault((mm.group(1), int(mm.group(2))), []).append(mm.group(3).strip())
        # only combos whose COMBO line was printed (a timeout can cut a combo mid-print)
        finished = set(re.findall(r'^COMBO \d+ (\[[^\]]*\])', txt, re.M))
        for mm in re.finditer(r'^COMP \d+ (\[[^\]]*\]) (\d+) dim=(\d+) zero=\[([^\]]*)\]', txt, re.M):
            combo, ci, dim = mm.group(1), int(mm.group(2)), int(mm.group(3))
            if combo not in finished:
                continue
            r = [int(x) for x in combo.strip('[] ').split(',')]
            zero = {int(x) for x in mm.group(4).split(',')} if mm.group(4).strip() else set()
            live = domino_words([w for k, w in enumerate(words, 1) if k not in zero])
            verdict = 'OPEN'
            if not live:
                verdict = 'DEAD_CASCADE'
            elif not min_degree_ok(monomial_graph(live)):
                verdict = 'DEAD_CAINES'
            else:
                live_k = {k for k, w in enumerate(words, 1) if w in live}
                for (rows, cols), ri in zip(s['blocks'], r):
                    ents = [(a, b) for k in live_k for a, b in entries_by_k[k] if a in rows and b in cols]
                    if (term_rank(ents) if ents else 0) < ri:
                        verdict = 'DEAD_TERM_RANK'; break
            comps.append({'combo': r, 'comp': ci, 'dim': dim, 'zero': sorted(zero), 'verdict': verdict})
            if verdict == 'OPEN':
                name = f"st{sid:03d}_{''.join(map(str, r))}_{ci}"
                P = "[" + ",".join(str(p) for p in s['P']) + "]" if s['P'] else "[]"
                ent = ",".join(entries(words))
                hdr = (f'load "SolvePipeline.m";\nDoHilbert := true;\n' + dim_header() + f'StratumId := {sid}; Combo := "{"".join(map(str, r))}"; CompId := {ci};\n'
                       f"N := {s['N']}; E := {s['e']}; P := {P}; NC := {s['NC']};\n"
                       f"Words := [{','.join(str(list(w)) for w in words)}];\nEntries := [{ent}];\n")
                # a component can be the whole space (zero ideal: no GEN lines)
                body = header + "Gens := [ R | " + ", ".join(gens.get((combo, ci), [])) + " ];\n"
                open(f'stageC/{name}.m', 'w').write(hdr + body + tmpl)
                jobs.append((s['NC'], dim, name))
        status = 'DONE' if done else ('NOT_RUN' if not txt else 'TIMEOUT')
        # a combo installed from interp5u (exact primes, completeness only checked mod p) carries this marker
        if done and re.search(r'^UNCERTIFIED_COVER', txt, re.M):
            status = 'DONE_UNCERT'
        # a combo installed from a node tree with unfinished nodes (e.g. the root torus node): only part of V(I)
        if done and re.search(r'^PARTIAL_TREE', txt, re.M):
            status = 'PARTIAL'
        summary[sid] = {'status': status, 'combos': ncombos, 'combos_done': combos_done, 'components': comps}
    jobs.sort()
    extra = []   # hand-made stage-C jobs (e.g. torsion splits written by split_torsion.py)
    if os.path.exists('stageC/extra_queue.txt'):
        extra = [l.strip() for l in open('stageC/extra_queue.txt') if l.strip()]
    open('stageC/queue.txt', 'w').write("\n".join([n + ".m" for _, _, n in jobs] + extra) + "\n")
    json.dump(summary, open('stageB_summary.json', 'w'), indent=1)
    from collections import Counter
    print("strata:", Counter(v['status'] for v in summary.values()))
    print("components:", Counter(c['verdict'] for v in summary.values() for c in v['components']))
    print(len(jobs), "stage-C jobs")


if __name__ == '__main__':
    main()
