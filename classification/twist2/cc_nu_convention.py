import json,sys,math,collections
sys.path.insert(0,'/home/cingalls/as-regular-project/fromClaude/twist2')
from strata_lib import snf, inv_unimod
P=json.load(open('/home/cingalls/as-regular-project/classify/strata.json'))
def v2(x):
    k=0
    while x%2==0: x//=2;k+=1
    return k
ks=collections.Counter(); pairs=collections.Counter(); one=[]
for s in P:
    T=s['T']; N=s['N']; e=s['e']; N2=2*N if N%2 else N
    e2=[x*(N2//N) for x in e]
    D,U,V=snf([list(a) for a in T]); r=sum(1 for i in range(min(len(D),4)) if D[i][i]); Vi=inv_unimod(V)
    Bs=[Vi[i] for i in range(r)]
    # nu = -eta : exponent of nu on v = eta(v) + |v|/2
    vals=[(sum(x*y for x,y in zip(e2,b)) + (N2//2)*sum(b))%N2 for b in Bs]
    m=N2//math.gcd(N2,*vals); k=v2(m)
    veta=[sum(x*y for x,y in zip(e2,b))%N2 for b in Bs]; meta=N2//math.gcd(N2,*veta)
    ks[k]+=1; pairs[(v2(meta),k)]+=1
    if m==1: one.append(s['id'])
print("k for nu:",sorted(ks.items()))
print("(k_eta,k_nu):",sorted(pairs.items()))
print("strata with nu-branch order 1 (every algebra is a twist of a CY algebra, nu'=1):",len(one))
