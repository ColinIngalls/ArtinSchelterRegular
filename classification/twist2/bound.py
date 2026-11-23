import itertools, math, sys, collections
from strata_lib import snf
n=int(sys.argv[1]); d=int(sys.argv[2])
def root(w):
    for p in range(1,d+1):
        if d%p==0 and w[:p]*(d//p)==w: return w[:p]
atoms=sorted({tuple(root(w).count(i) for i in range(n)) for w in itertools.product(range(n),repeat=d)})
print("atoms:",len(atoms))
def vp(x,p):
    k=0
    while x and x%p==0: x//=p;k+=1
    return k
ps=[p for p in (2,3,5,7) if d%p==0]
best={p:(0,None) for p in ps}; maxexp=1
for r in range(1,n+1):
    for S in itertools.combinations(atoms,r):
        D,U,V=snf([list(a) for a in S])
        if any(D[i][i]==0 for i in range(r)): continue
        e=D[r-1][r-1]; maxexp=max(maxexp,e)
        for p in ps:
            k=vp(e,p)
            if k>best[p][0]: best[p]=(k,S)
print("max exponent of torsion:",maxexp)
for p in ps: print("p=%d: max v_p = %d  e.g. %s"%(p,best[p][0],best[p][1]))
