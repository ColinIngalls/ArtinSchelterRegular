"""Data for the revised corollaries (nu = -eta, Mori-Smith Nakayama).
Cor 1: per stratum (and over all closed sets), nu-branch order m, k = v2(m), power twist e = n or n^2 (= 1 mod 4),
       canonical point of order 2^k in the twisted branch.
Table: all nu' in mu_q^4 (q | 32, exact order q) up to S4 x Gal passing
       F1: S(-nu') is one of the 136 surviving closed sets;  F2: q = 2-part of the nu-branch order of S(-nu');
       plus Cor-1 values; Cor-2 status from cc_final_values.json + stage-B status."""
import itertools, math, json, collections
exec(open('strata.py').read().split('results = {}')[0])
exec(open('cc_orbit_strata.py').read().split("print('\\n=== allowed")[0].split('for q in (4, 8):')[0])
def v2(x):
    k = 0
    while x % 2 == 0: x //= 2; k += 1
    return k
def sat(T):
    D, U, V = snf([list(a) for a in sorted(T)]); r = sum(1 for i in range(min(len(D), 4)) if D[i][i]); Vi = inv_unimod(V)
    return [Vi[i] for i in range(r)]
def nuclass(T, Fq, q):   # values of nu = zeta_q^F on a basis of Lambda^sat, as fractions mod 1
    from fractions import Fraction as Fr
    return [Fr(sum(f * b for f, b in zip(Fq, bb)), q) % 1 for bb in sat(T)]
def order(vals): return math.lcm(1, *[x.denominator for x in vals])
# ---- Cor 1 over all closed sets (no filters) and the 136 strata, in nu terms
allk = collections.Counter()
for T in closed:
    Ts = sorted(T); B = sat(T)
    for b in branches(T):
        N = b['N']; E = b['E']      # eta0 = zeta_N^E
        N2 = 2 * N
        F = [(2 * e + N) % N2 for e in E]     # nu0 = -eta0 = zeta_{2N}^F
        allk[v2(order(nuclass(T, F, N2)))] += 1
print('Cor1 nu, all closed sets, all branches: k counts', dict(sorted(allk.items())))
P = json.load(open('/home/cingalls/as-regular-project/classify/strata.json'))
Bst = json.load(open('stageB_summary_m2box_1009.json'))
cor1 = {}
for s in P:
    T = [tuple(a) for a in s['T']]; N2 = 2 * s['N']
    F = [(2 * e + s['N']) % N2 for e in s['e']]
    vals = nuclass(T, F, N2); m = order(vals); k = v2(m); n = m >> k; e = n if n % 4 == 1 else n * n
    q = 2 ** k; target = [(x * e) % 1 for x in vals]
    best = None
    for G in itertools.product(range(q), repeat=4):
        if nuclass(T, G, q) != target: continue
        kk = (sum(1 for g in G if g), canon(G, q) if q > 1 else (0, 0, 0, 0))
        if best is None or kk < best: best = kk
    cor1[s['id']] = (q, best[1])
c1count = collections.Counter(cor1.values())
print('Cor1 nu strata k:', collections.Counter(v2(q) for q, _ in cor1.values()))
# ---- possible values
fin = json.load(open('cc_final_values.json'))
realised = collections.defaultdict(list)
for n, v in fin.items(): realised[(v[0], eval(v[1]) if v[1] else None)].append(n)
rows = []
for q in (1, 2, 4, 8, 16, 32):
    seen = set()
    for F in itertools.product(range(q), repeat=4):
        if q > 1 and math.gcd(q, *F) != 1: continue
        c = canon(F, q) if q > 1 else (0, 0, 0, 0)
        if c in seen: continue
        seen.add(c)
        E = [(2 * f + q) % (2 * q) for f in c]
        T = frozenset(a for a in ATOMS if sum(e * x for e, x in zip(E, a)) % (2 * q) == 0)
        f1 = bool(T) and survives(T, False)
        f2 = f1 and (lambda m: m & -m)(order(nuclass(T, c, q))) == q
        ids = skey.get(key(sorted(T), E, 2 * q), []) if f1 else []
        c1 = c1count.get((q, c), 0)
        if not (f2 or c1): continue
        sid = ids[0] if ids else None
        st = Bst[str(sid)]['status'] if sid else None
        wit = sorted(realised.get((q, c), []))
        status = 'certified' if wit else ('open' if st != 'DONE' else 'excluded')
        if not f2: status = 'not minimal (F2)'
        rows.append(dict(q=q, F=c, f1=f1, f2=f2, stratum=sid, stratum_status=st, cor1=c1, status=status, n=len(wit), wit=wit[:3]))
for r in rows: print(r)
json.dump(rows, open('cc_table_rows.json', 'w'))
