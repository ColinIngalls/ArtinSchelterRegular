import json,sys,math,re,collections
sys.path.insert(0,'/home/cingalls/as-regular-project/fromClaude/twist2')
from strata_lib import snf, inv_unimod
C='/home/cingalls/as-regular-project/classify/'
P={s['id']:s for s in json.load(open(C+'strata.json'))}
B=json.load(open(sys.argv[1]))
cands=json.load(open(C+'status_1006/candidates.json'))
def atom(w):
    w=tuple(int(c)-1 for c in w)
    for p in (1,2,4):
        if w[:p]*(4//p)==w: r=w[:p];break
    return tuple(r.count(i) for i in range(4))
def v2(x):
    k=0
    while x%2==0: x//=2;k+=1
    return k
def info(S,e,N):
    D,U,V=snf([list(a) for a in S]); r=sum(1 for i in range(min(len(D),4)) if D[i][i]); Vi=inv_unimod(V)
    Bs=[Vi[i] for i in range(r)]
    vals=[sum(x*y for x,y in zip(e,b))%N for b in Bs]
    m=N//math.gcd(N,*vals) if N>1 else 1
    par=[sum(b)%2 for b in Bs]
    cy=any(all((2*f*x)%(2*N)==(N*p)%(2*N) for x,p in zip(vals,par)) for f in range(1,4*N+1,4))
    return m,r,cy
rows=[]; miss=[]
for name,v in cands.items():
    mm=re.match(r'st(\d+)_(\d+)_(\d+)(g\d+)?$',name)
    sid,combo,ci=int(mm.group(1)),[int(c) for c in mm.group(2)],int(mm.group(3))
    s=P[sid]; comps=B[str(sid)]['components']
    hit=[c for c in comps if c['combo']==combo and c['comp']==ci]
    if len(hit)!=1: miss.append(name); continue
    z=set(hit[0]['zero'])
    sup=sorted({atom(w) for i,w in enumerate(s['words'],1) if i not in z})
    mT,rT,cyT=info([tuple(a) for a in s['T']],s['e'],s['N'])
    mS,rS,cyS=info(sup,s['e'],s['N'])
    rows.append(dict(name=name,sid=sid,kT=v2(mT),mT=mT,kS=v2(mS),mS=mS,rS=rS,cyT=cyT,cyS=cyS,regular=v.get('regular'),R=v.get('R'),KS=v.get('KS'),full=len(sup)==len(s['T'])))
print("missing:",miss)
print("candidates:",len(rows))
print("k from stratum T:",sorted(collections.Counter(r['kT'] for r in rows).items()))
print("k from support  :",sorted(collections.Counter(r['kS'] for r in rows).items()))
print("max kS:",max(r['kS'] for r in rows), [ (r['name'],r['mS']) for r in rows if r['kS']>=4])
print("candidates with support smaller than T:",sum(not r['full'] for r in rows))
print("CY-twistable via T:",sum(r['cyT'] for r in rows),"via support:",sum(r['cyS'] for r in rows))
print("strata containing a CY-twistable candidate (support):",sorted({r['sid'] for r in rows if r['cyS']}))
for r in rows:
    if r['kT']>=4: print(r)
json.dump(rows,open(sys.argv[2],'w'))
