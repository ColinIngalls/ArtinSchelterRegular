import pickle, collections, math
exec(open("strata.py").read().split("results = {}")[0])
def v2(x):
    k=0
    while x%2==0: x//=2;k+=1
    return k
ks=collections.Counter(); best=None
for T in closed:
    for b in branches(T):
        k=v2(b["m"]); ks[k]+=1
        if best is None or k>best[0]: best=(k,b["m"],sorted(T))
print("all branches, no filters: 2-adic k counts", dict(sorted(ks.items())))
print("max:",best)
