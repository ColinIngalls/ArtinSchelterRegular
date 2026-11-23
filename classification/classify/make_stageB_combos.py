"""Split timed-out stage-B strata into one job per unfinished rank combo:
stageB/stNNN_cK.m (log stNNN_cK.log, merged with stNNN.log by collect_B.py).
Caps come from the stratum log's `caps=` line; strata that never printed it
(stuck computing generic block ranks) use the term rank of each block as the
cap -- an upper bound on the generic rank, so the combo list is a superset
(combos above the generic rank only produce components that get dropped).
Appends the new jobs to stageB/queue.txt (the scheduler skips finished ones).
Usage: python3 make_stageB_combos.py [skip ids...]"""
import itertools, json, os, re, sys
from atoms import delta_terms, ROW, COL, NREL, outer_of, mid_of
from make_stageB import stageB_source
from collect_B import term_rank


def caps_from_term_rank(s):
    words = [tuple(int(ch) for ch in w) for w in s['words']]
    ents = [(ROW[outer_of(u)], COL[mid_of(u)]) for w in words for u in delta_terms(w)]
    caps = []
    for rows, cols in s['blocks']:
        e = [(a, b) for a, b in ents if a in rows and b in cols]
        caps.append(min(term_rank(e) if e else 0, len(cols) - 1))
    for i, j in s['dual_pairs']:
        caps[i - 1] = caps[j - 1] = min(caps[i - 1], caps[j - 1])
    return caps


def main():
    skip = {int(x) for x in sys.argv[1:]}
    new = []
    for s in json.load(open('strata.json')):
        sid = s['id']
        if sid in skip:
            continue
        txt = open(f'stageB/st{sid:03d}.log').read() if os.path.exists(f'stageB/st{sid:03d}.log') else ''
        if not txt or re.search(r'^STRATUM \d+ DONE', txt, re.M):
            continue
        m = re.search(r'caps=\[([^\]]*)\]', txt)
        caps = [int(x) for x in m.group(1).split(',')] if m else caps_from_term_rank(s)
        done = {tuple(int(x) for x in c.split(','))
                for c in re.findall(r'^COMBO \d+ \[([^\]]*)\]', txt, re.M)}
        combos = [r for r in itertools.product(*[range(c + 1) for c in caps])
                  if sum(r) == NREL and all(r[i - 1] == r[j - 1] for i, j in s['dual_pairs'])]
        todo = [r for r in combos if r not in done]
        print(f"st{sid:03d} caps={caps}{'' if m else ' (term rank)'} combos={len(combos)} todo={len(todo)}")
        for r in todo:
            name = f"st{sid:03d}_c{''.join(map(str, r))}"
            open(f'stageB/{name}.m', 'w').write(stageB_source(s, r))
            new.append((s['NC'], name))
    with open('stageB/queue.txt', 'a') as f:
        f.write("".join(n + ".m\n" for _, n in sorted(new)))
    print(len(new), "per-combo jobs")


if __name__ == '__main__':
    main()
