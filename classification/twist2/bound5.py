import itertools, math, collections, numpy as np, time
from strata_lib import snf
n=d=5; p=5
def root(w):
    for q in range(1,d+1):
        if d%q==0 and w[:q]*(d//q)==w: return w[:q]
atoms=sorted({tuple(root(w).count(i) for i in range(n)) for w in itertools.product(range(n),repeat=d)})
A=np.array(atoms,dtype=float); na=len(atoms); print("atoms",na)
def vp(x):
    x=abs(int(x)); k=0
    while x and x%p==0: x//=p;k+=1
    return k
def exact_vp(S):
    D,U,V=snf([list(a) for a in S]); r=len(S)
    if any(D[i][i]==0 for i in range(r)): return -1
    return vp(D[r-1][r-1])
best=0; ex=None
# r<=3 exactly
for r in (1,2,3):
    for S in itertools.combinations(atoms,r):
        k=exact_vp(S)
        if k>best: best,ex=k,S
print("r<=3 best",best,ex)
# r=4: v5(d4) <= v5(gcd of 4x4 minors); r=5: v5(d5) <= v5(det)
t0=time.time()
for r in (4,5):
    cand=collections.defaultdict(list)
    idx=np.arange(na)
    for head in itertools.combinations(range(na),r-2):
        start=head[-1]+1
        if start>na-2: continue
        rest=np.array(list(itertools.combinations(range(start,na),2)))
        M=np.empty((len(rest),r,n))
        for t,h in enumerate(head): M[:,t,:]=A[h]
        M[:,r-2,:]=A[rest[:,0]]; M[:,r-1,:]=A[rest[:,1]]
        if r==5:
            g=np.rint(np.abs(np.linalg.det(M))).astype(np.int64)
        else:
            g=np.zeros(len(rest),dtype=np.int64)
            for c in range(n):
                sub=np.delete(M,c,axis=2)
                g=np.gcd(g,np.rint(np.abs(np.linalg.det(sub))).astype(np.int64))
        nz=g>0
        v=np.zeros(len(g),dtype=np.int64); gg=g.copy()
        for _ in range(6):
            div=(gg%p==0)&nz; v+=div; gg=np.where(div,gg//p,gg)
        for i in np.nonzero(v>best)[0]:
            cand[int(v[i])].append(tuple(head)+tuple(rest[i]))
    print("r=%d prefilter done %.0fs; candidate counts by v5(minor gcd):"%(r,time.time()-t0),
          {k:len(c) for k,c in sorted(cand.items())})
    for k in sorted(cand,reverse=True):
        if k<=best: break
        for I in cand[k]:
            e=exact_vp([atoms[i] for i in I])
            if e>best: best,ex=e,[atoms[i] for i in I]
            if best==k: break
    print("after r=%d: best v5 = %d, e.g. %s"%(r,best,ex))
