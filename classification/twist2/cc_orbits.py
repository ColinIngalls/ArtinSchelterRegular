"""All nu in mu_q^4 of exact order q (q = 4, 8) up to S4 x Gal; which are stratum points (eta = -nu), which are
realised as minimal Nakayamas (certified table), and the values of the uncertified candidates."""
import itertools, math, json, collections
exec(open('strata.py').read().split('# ---------------- enumerate closed sets')[0])
src = open('strata.py').read()
exec(src[src.index('# ---------------- filters'):src.index('# ---------------- branches')])
def canon(F, q):
    units = [u for u in range(1, q) if math.gcd(u, q) == 1]
    return min(tuple(sorted((u * x) % q for x in F)) for u in units)
fin = json.load(open('cc_final_values.json'))
realised = collections.defaultdict(list)
for n, v in fin.items(): realised[(v[0], v[1])].append(n)
rows = json.load(open('cc_minimal_nu.json'))
unc = collections.defaultdict(list)
for r in rows:
    if not r['regular']: unc[(r['mmin'], str(tuple(r['can'][1])) if r['can'] else None)].append(r['name'])
for q in (2, 4, 8):
    orbs = sorted({canon(F, q) for F in itertools.product(range(q), repeat=4) if math.gcd(q, *F) == 1})
    print('\nq=%d: %d orbits of exact order %d' % (q, len(orbs), q))
    for F in orbs:
        # eta = -nu: exponent mod 2q
        E = [(2 * f + q) % (2 * q) for f in F]
        T = frozenset(a for a in ATOMS if sum(e * x for e, x in zip(E, a)) % (2 * q) == 0)
        st = 'no atoms' if not T else ('STRATUM POINT' if survives(T, False) else 'killed (cascade/connectivity)')
        key = (q, str(F))
        rl = realised.get(key, []); ul = unc.get(key, [])
        print('  ', F, '%-30s' % st, 'certified-minimal families: %3d' % len(rl), (sorted(rl)[:2] if rl else ''),
              ('| uncertified cands: %s' % ul) if ul else '')
