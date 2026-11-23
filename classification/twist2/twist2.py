import pickle, math, itertools, collections
import sys; sys.setrecursionlimit(10000)
strata = pickle.load(open("strata.pkl","rb"))[False]
PERMS = list(itertools.permutations(range(4)))
def v2(x):
    k=0
    while x%2==0: x//=2; k+=1
    return k
rows=[]
for key,(T,b) in strata.items():
    N,E,m,r = b["N"],b["E"],b["m"],b["r"]
    ordeta0 = N//math.gcd(N,*E)
    assert ordeta0==m, (ordeta0,m)
    k=v2(m); n=m>>k
    e = n if n%4==1 else n*n
    Ep=[(e*x)%N for x in E]
    q=2**k
    F=[x*q//N for x in Ep]          # eta' = zeta_{2^k}^F
    assert all(x*q % N==0 for x in Ep)
    # canonical up to S4 x Gal(Q(zeta_q)): min over perms and units
    units=[u for u in range(1,q+1) if math.gcd(u,q)==1] if q>1 else [1]
    can=min(tuple(sorted((u*x)%q for x in F)) for u in units)
    rows.append(dict(T=T,r=r,m=m,k=k,n=n,e=e,E=E,N=N,F=F,can=can,q=q))
print("class orders m:", collections.Counter(x["m"] for x in rows))
print("2-adic k:", collections.Counter(x["k"] for x in rows))
print("odd parts n:", collections.Counter(x["n"] for x in rows))
fin=collections.Counter((x["q"],x["can"]) for x in rows)
print("distinct eta' up to S4xGal (multiset of exponents):", len(fin))
for (q,c),cnt in sorted(fin.items()): print(q,c,cnt)
pickle.dump(rows,open("rows.pkl","wb"))
