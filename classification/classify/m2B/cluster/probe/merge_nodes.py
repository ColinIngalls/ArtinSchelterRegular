#!/usr/bin/env python3
"""merge_nodes.py OUT NODEFILES...: concatenate node prime files, dropping textually identical primes
(node GBs are printed canonically), so m2b_assemble2.m2 dedups/minimises ~10x fewer ideals."""
import sys
seen, out = set(), []
for f in sys.argv[2:]:
    cur = None
    for l in open(f):
        l = l.rstrip()
        if l == "PRIME":
            if cur is not None: out.append(cur)
            cur = []
        elif l.startswith("PG "): cur.append(l)
    if cur is not None: out.append(cur)
with open(sys.argv[1], "w") as g:
    for p in out:
        k = tuple(sorted(p))
        if k in seen: continue
        seen.add(k); g.write("PRIME\n" + "".join(x + "\n" for x in p))
    g.write("DONE %d merged from %d node files\n" % (len(seen), len(sys.argv) - 2))
