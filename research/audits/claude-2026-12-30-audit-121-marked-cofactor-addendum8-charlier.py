# Independent float check of forbidden-monomial square norms (Charlier diagonalization), R0 in {1.1, 2, 3}
import numpy as np, itertools, math
def ends(R0):
    e=[round(.10+.05*i,4) for i in range(19)]+[round(1.1+.1*i,4) for i in range(10)]+[2.25+.25*i for i in range(8)]+[4.5+.5*i for i in range(12)]+[12,16]
    e=[x for x in e if x<R0]+[R0]; return e
def norm(R0,maxdeg=3):
    e=ends(R0); L=e[:-1]; U=e[1:]; k=len(L); mu=[math.log(u/l) for l,u in zip(L,U)]
    mons=[]
    for deg in range(1,maxdeg+1):
        for ids in itertools.combinations_with_replacement(range(k),deg):
            if sum(L[i] for i in ids)>=1-1e-12 and sum(U[i] for i in ids)<=R0+1e-12:
                if deg==3 and max(U[i] for i in ids)>2: continue
                mons.append(tuple(sorted(ids)))
    # Charlier coords: multi-index j <= d
    def cnt(ids): 
        c={} 
        for i in ids: c[i]=c.get(i,0)+1
        return c
    coords={():0}
    rows=[]
    for m in mons:
        d=cnt(m); items=list(d.items()); ent={}
        for js in itertools.product(*[range(v+1) for _,v in items]):
            key=tuple((i,j) for (i,_),j in zip(items,js) if j>0)
            val=1.0
            for (i,v),j in zip(items,js): val*=mu[i]**(v-j)/math.factorial(v-j)
            ent[key]=val; coords.setdefault(key,len(coords))
        rows.append(ent)
    n=len(coords); M=np.zeros((n,len(mons)))
    for c_,ent in enumerate(rows):
        for key,val in ent.items(): M[coords[key],c_]=val
    wts=np.zeros(n)
    for key,idx in coords.items():
        w=1.0
        for i,j in key: w*=mu[i]**j/math.factorial(j)
        wts[idx]=w
    target=np.zeros(n); target[0]=1
    sw=np.sqrt(wts); lam,*_=np.linalg.lstsq(M*sw[:,None],target*sw,rcond=None)
    r=target-M@lam; return (wts*r*r).sum(), len(mons), n
for R0 in (1.1,2,3):
    v,nm,nc=norm(R0); print(f"R0={R0}: monomials {nm}, coords {nc}, float min norm {v:.6f}; single gap 1/(1+log R0) {1/(1+math.log(R0)):.6f}")
