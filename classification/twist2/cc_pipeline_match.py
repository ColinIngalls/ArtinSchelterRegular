import sys, json, math, itertools, pickle, collections
sys.path.insert(0,'/home/cingalls/as-regular-project/fromClaude/twist2')
from strata_lib import snf, inv_unimod
P=json.load(open('/home/cingalls/as-regular-project/classify/strata.json'))
def v2(x):
    k=0
    while x%2==0: x//=2;k+=1
    return k
def satbasis(T):
    D,U,V=snf([list(a) for a in T]); r=sum(1 for i in range(min(len(D),4)) if D[i][i]); Vi=inv_unimod(V)
    return [Vi[i] for i in range(r)]
out=[]
for s in P:
    T=[tuple(a) for a in s['T']]; N=s['N']; e=s['e']
    B=satbasis(T)
    vals=[sum(x*y for x,y in zip(e,b))%N for b in B]
    m=N//math.gcd(N,*vals) if N>1 else 1
    k=v2(m); n=m>>k; E=n if n%4==1 else n*n
    # CY reachable: exists odd exponent f = 1 mod 4 with eta^f = (-1)^{|v|} on Lambda^sat
    par=[sum(b)%2 for b in B]  # -1 character: value 1/2 * |v|
    cy=False
    for f in range(1,4*N+1,4):
        if all((2*f*x) % (2*N) == (N*p) % (2*N) for x,p in zip(vals,par)): cy=True;break
    # eta=+1 reachable (Lemma's order-m point when k=0)
    plus = (m==1)
    out.append(dict(id=s['id'],r=s['rank'],N=N,e=e,T=T,m=m,k=k,cy=cy,plus=plus))
print("k counts",collections.Counter(o['k'] for o in out))
print("CY-twistable (branch of eta^f, f=1 mod 4, contains -1):",sum(o['cy'] for o in out))
print("eta=+1 reachable (m=1):",sum(o['plus'] for o in out))
print("cy by k",collections.Counter((o['k'],o['cy']) for o in out))
print("CY strata:",[o['id'] for o in out if o['cy']])
for o in out:
    if o['k']>=4: print(o)
json.dump(out,open(sys.argv[1],'w'))
