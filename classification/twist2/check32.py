import itertools, math
from strata_lib import snf, inv_unimod
T=[(0,0,1,3),(0,2,1,1),(1,0,3,0),(2,1,1,0)]
eta=[9,17,29,1]; N=32
C1=[(0,1,1,2),(1,2,1,0),(2,0,1,1)]   # Caines case 1
C2=[(0,1,1,2),(1,2,1,0),(3,0,1,0)]   # Caines case 2
def pv(v,p):
    o=[0]*4
    for i in range(4): o[p[i]]=v[i]
    return tuple(o)
for name,C in (("Caines1",C1),("Caines2",C2)):
    hits=[]
    for p in itertools.permutations(range(4)):
        Cp=sorted(pv(a,p) for a in C)
        if set(Cp)<=set(T): hits.append((p,Cp))
    print(name,"contained in T (up to S4):",bool(hits), hits[:2])
# order of eta restricted to the saturation of every 3-subset of T
for S in itertools.combinations(T,3):
    D,U,V=snf([list(a) for a in S]); r=sum(1 for i in range(3) if D[i][i]); Vi=inv_unimod(V)
    basis=[Vi[i] for i in range(r)]
    vals=[sum(e*b for e,b in zip(eta,v))%N for v in basis]
    m=N//math.gcd(N,*vals)
    print("subset",S,"rank",r,"invariant factors",[D[i][i] for i in range(r)],"order of eta on saturation:",m)
