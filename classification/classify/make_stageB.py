"""Write one stage-B Magma file per stratum into stageB/, queue ordered by
difficulty (strata.json is already sorted easiest first)."""
import json, os
from atoms import delta_terms, DIM, NREL, ROW, COL, outer_of, mid_of

HERE = os.path.dirname(os.path.abspath(__file__))


def entries(words):
    """<row, col, k, eta-exponent> of every term of every delta"""
    return [f"<{ROW[outer_of(u)]},{COL[mid_of(u)]},{k},{list(e)}>"
            for k, w in enumerate(words, 1) for u, e in delta_terms(w).items()]


def dim_header():
    return f"D := {DIM}; NR := {len(ROW)}; NRel := {NREL};\n"


def stageB_source(s, only=()):
    """stage-B file for stratum s; `only` = a single rank combo to run"""
    words = [tuple(int(ch) for ch in w) for w in s['words']]
    ent = entries(words)
    blocks = ",".join(f"<{b[0]},{b[1]}>" for b in s['blocks'])
    pairs = ",".join(f"<{i},{j}>" for i, j in s['dual_pairs'])
    P = "[" + ",".join(str(p) for p in s['P']) + "]" if s['P'] else "[]"
    hdr = (f"// stratum {s['id']}: rank {s['rank']}, T = {s['T']}, contains ref {s['contains_ref']}\n"
           + dim_header() +
           f"StratumId := {s['id']}; N := {s['N']}; E := {s['e']}; P := {P};\n"
           f"NC := {s['NC']};\nEntries := [{','.join(ent)}];\nBlocks := [{blocks}];\n"
           f"DualPairs := [{pairs}];\nOnlyCombo := {list(only)};\n")
    return hdr + open(os.path.join(HERE, 'stageB_template.m')).read()


if __name__ == '__main__':
    os.makedirs('stageB', exist_ok=True)
    names = []
    for s in json.load(open('strata.json')):
        name = f"st{s['id']:03d}"
        open(f'stageB/{name}.m', 'w').write(stageB_source(s))
        names.append(name)
    open('stageB/queue.txt', 'w').write("\n".join(n + ".m" for n in names) + "\n")
    print(len(names), "stage-B files")
