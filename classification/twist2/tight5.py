import itertools, math
from strata_lib import snf, hnf, in_lattice, inv_unimod
n=d=5
def root(w):
    for q in range(1,d+1):
        if d%q==0 and w[:q]*(d//q)==w: return w[:q]
atoms=sorted({tuple(root(w).count(i) for i in range(n)) for w in itertools.product(range(n),repeat=d)})
S=[(0,0,0,1,4),(0,0,1,3,1),(0,1,3,0,1),(0,4,1,0,0)]
H=hnf(S); T=sorted(a for a in atoms if in_lattice(a,H))
print("closure T:",T)
D,U,V=snf([list(a) for a in T]); r=sum(1 for i in range(min(len(D),n)) if D[i][i]); dd=[D[i][i] for i in range(r)]
print("rank",r,"invariant factors",dd)
N=math.lcm(*dd)
def w(a): return [sum(a[j]*V[j][i] for j in range(n)) for i in range(n)]
found=0
for k in itertools.product(*[range(x) for x in dd]):
    a_=[k[i]*(N//dd[i]) for i in range(r)]
    m=N//math.gcd(N,*a_)
    if m%125: continue
    ok=all(any(w(a)[i] for i in range(r,n)) or sum(a_[i]*w(a)[i] for i in range(r))%N for a in atoms if a not in T)
    if ok:
        found+=1
        if found==1:
            E=[sum(a_[i]*V[j][i] for i in range(r))%N for j in range(n)]
            print("branch of order",m,"; torsion point eta0 = zeta_%d^%s"%(N,E))
print("branches of order 125:",found)
