import pickle, math, itertools, collections
from strata_lib import snf, inv_unimod
rows = pickle.load(open("rows.pkl","rb"))
def satbasis(T):
    D,U,V = snf([list(a) for a in sorted(T)])
    r = sum(1 for i in range(min(len(D),4)) if D[i][i])
    Vi = inv_unimod(V)
    return [Vi[i] for i in range(r)], r
def canon(F,q):
    units=[u for u in range(1,q+1) if math.gcd(u,q)==1] if q>1 else [1]
    return min(tuple(sorted((u*x)%q for x in F)) for u in units)
out=[]
for x in rows:
    q=x["q"]; F=x["F"]; B,r=satbasis(x["T"])
    def ev(G,v): return sum(g*a for g,a in zip(G,v))%q
    target=[ev(F,b) for b in B]
    best=None
    for G in itertools.product(range(q),repeat=4):
        if [ev(G,b) for b in B]!=target: continue
        if any(ev(G,a) for a in x["T"]): continue
        key=(sum(1 for g in G if g), canon(G,q))
        if best is None or key<best[0]: best=(key,G)
    x["Fbest"]=best[1]; x["canbest"]=best[0][1]
    out.append(x)
fin=collections.Counter((x["q"],x["canbest"]) for x in out)
print("distinct canonical eta' up to S4xGal:",len(fin))
for (q,c),cnt in sorted(fin.items()):
    ranks=collections.Counter(y["r"] for y in out if (y["q"],y["canbest"])==(q,c))
    print(f"q={q:2d} exps={c}  strata={cnt}  by rank={dict(sorted(ranks.items()))}")
pickle.dump(out,open("rows2.pkl","wb"))
