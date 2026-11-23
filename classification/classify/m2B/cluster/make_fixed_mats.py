#!/usr/bin/env python3
"""make_fixed_mats.py MAT n a1,a2,a3,a4 chi OUTPREFIX
Fixed locus of the diagonal symmetry g = diag(z^a1, .., z^a4) (z = primitive n-th root of 1) on a ONE-block stage-B
combo (st134-136: 16x16 block of rank R, rows/cols = pairs (a,b) in the order 11,12,..,44, entry ((a,b),(c,d)) =
coefficient of the word abcd).  Projectively, g-fixed points are eigenvectors: keep the coefficients whose word has
weight a_a+a_b+a_c+a_d = chi mod n, set the rest to 0 (M2ZERO).  Then entry ((a,b),(c,d)) can be nonzero only if
w(ab) + w(cd) = chi, so the block splits into the blocks rows{w(ab)=w} x cols{w(cd)=chi-w}; rank R = sum of the
block ranks.  Writes one mat per rank combo: OUTPREFIX_c<r1>-<r2>-...mat (M2BLOCK per block + M2ZERO), and prints
the combos with the number of surviving coefficients.  Every such mat is an ordinary multi-block combo for
m2b_slice.m2 / the node trees (the minors are small)."""
import sys, re, itertools
mat, n, a, chi, outp = sys.argv[1], int(sys.argv[2]), [int(x) for x in sys.argv[3].split(',')], int(sys.argv[4]), sys.argv[5]
L = open(mat).read().split('\n')
hdr = L[0].split(); m, nc = int(hdr[1]), int(hdr[2])
assert m == 0
cyc = [l for l in L if l.startswith('CYC ')]
i = [k for k, l in enumerate(L) if l.startswith('M2BLOCK')]
assert len(i) == 1, 'one-block combos only'
b = L[i[0]].split(); R, nr, ncol = int(b[2]), int(b[3]), int(b[4]); assert nr == ncol == 16
rows = [[e.strip() for e in L[i[0] + 1 + r][L[i[0] + 1 + r].index('[') + 1:L[i[0] + 1 + r].rindex(']')].split(',')] for r in range(16)]
assert all(len(row) == 16 for row in rows)
pairs = [(p, q) for p in range(4) for q in range(4)]
wt = lambda ls: sum(a[x] for x in ls) % n
# weight of each variable v_k from its positions (must be consistent)
vw = {}
for r in range(16):
    for c in range(16):
        for v in re.findall(r'v_(\d+)', rows[r][c]):
            w = wt(pairs[r] + pairs[c])
            assert vw.setdefault(int(v), w) == w, ('inconsistent weight', v)
assert len(vw) == nc
zero = sorted(k for k in vw if vw[k] != chi)
keep = nc - len(zero)
def ent(r, c):
    e = rows[r][c]
    return '0' if any(int(v) in zero for v in re.findall(r'v_(\d+)', e)) else e
blocks = []
for w in range(n):
    R_ = [r for r in range(16) if wt(pairs[r]) == w]
    C_ = [c for c in range(16) if wt(pairs[c]) == (chi - w) % n]
    if R_ and C_ and any(ent(r, c) != '0' for r in R_ for c in C_):
        blocks.append((R_, C_))
# rows/cols not in any block must be zero rows (fine: they contribute rank 0)
caps = [min(len(R_), len(C_)) for R_, C_ in blocks]
combos = [cb for cb in itertools.product(*[range(cp + 1) for cp in caps]) if sum(cb) == R]
print(f'{mat}: g = diag z^{a} (n={n}), chi={chi}: {keep} of {nc} coefficients, blocks',
      [f'{len(R_)}x{len(C_)}' for R_, C_ in blocks], 'combos', len(combos))
for cb in combos:
    name = f'{outp}_c' + '-'.join(map(str, cb)) + '.mat'
    with open(name, 'w') as f:
        f.write(L[0] + '\n')
        for l in cyc: f.write(l + '\n')
        for bi, ((R_, C_), r) in enumerate(zip(blocks, cb)):
            if r >= min(len(R_), len(C_)): continue      # full rank allowed: no condition
            f.write(f'M2BLOCK {bi + 1} {r} {len(R_)} {len(C_)}\n')
            for rr in R_:
                f.write('M2ROW [ ' + ', '.join(ent(rr, cc) for cc in C_) + ' ]\n')
        f.write('M2ZERO [ ' + ', '.join(map(str, zero)) + ' ]\n')
    print(' ', name, cb)
