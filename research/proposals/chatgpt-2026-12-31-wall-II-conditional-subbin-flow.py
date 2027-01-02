"""Conditional sub-bin count + exponent slack flow: exact dual separator.
A numerical LP only proposes signed coefficients and row Lagrange multipliers.
Every reported lower bound is recomputed with rational outward arithmetic.
"""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
import runpy,json,sys,os,numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,hstack,vstack,coo_matrix
root=Path(__file__).resolve().parent
m=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-mixed-slack-flow.py'))
f=m['f'];b0=m['b0'];j=m['j'];D=m['D'];L=m['L'];U=m['U'];d=m['d'];h=m['h'];slack=m['slack'];T=b0['tupleT']

@lru_cache(None)
def subtargets(J):
    ans=[]
    eq=f['eq']
    for lab,lo,hi in [(('T',()),F(1),F(1))]+[row for row in eq if row[0][0]=='T']:
        ids=lab[1];cc=dict(ids);t1=sum(U[k]*v for k,v in ids)
        for k in range(len(L)):
            if t1+U[k]>=h:continue
            l,u=j['logb'](U[k]/L[k]);c=cc.get(k,0)
            for a in range(J):
                v=L[k]+D[k]*F(a,J);w=v+D[k]/J
                lp,up=j['logb'](w/v)
                low=lo*(1+c/u)*lp;high=hi*(1+c/l)*up
                assert 0<low<=high
                ans.append((('count',ids,k,a,'1'),low,high))
                if t1+U[k]+d<h:
                    ans.extend([(('count',ids,k,a,'R'),d*low,d*high),(('count',ids,k,a,'Z'),low/2,high/2)])
                if t1+U[k]+2*d<h:
                    ans.extend([(('count',ids,k,a,'R2'),3*d*d*low/2,3*d*d*high/2),(('count',ids,k,a,'RZ'),5*d*low/6,5*d*high/6),(('count',ids,k,a,'Z2'),low/2,high/2)])
    return ans

def rowsets(J,mode):
    old=[(('slack',)+key,lo,hi) for key,lo,hi in m['target_rows']('oldmix')]
    eq=old+(subtargets(J) if mode=='submixsel' else [])
    selected=[(('slack',)+key,F(0),cap) for key,cap in m['selected_rows']('sel')]
    return eq,selected

def k_index(key):return key[2]

def rowcoef(p,key,a,x):
    if key[0]=='slack':return m['rowfactor'](p,key[1:])*x
    _,ids,k,a0,typ=key
    return T(p[1],ids)*m['fact'](p,typ) if a0==a else F(0)

def data(path):
    w=json.load(open(path));pts=[b0['point'](p[:5]) for p in w['points']];W=[F(p[-1]) for p in w['points']];q=F(w['correction_bound']);err=[q*v if i in w['basis'] else F(0) for i,v in enumerate(W)];return pts,W,err

def generate(path,J,mode,output):
    pts,W,err=data(path);eq,sel=rowsets(J,mode);rows=eq+sel;ne=len(eq);m0=len(rows)
    # Two interval endpoints for every subcell; feasible allocation means nonnegative masses.
    vs=[];ni={}
    for i,p in enumerate(pts):
        for k,n in enumerate(p[1]):
            if not n:continue
            ni[i,k]=len(ni)
            for a in range(J):
                for e in [0,1]:vs.append((i,k,a,D[k]*F(a+e,J)))
    n0=len(vs);rr=[];cc=[];val=[]
    for t,(i,k,a,x) in enumerate(vs):
        rr.extend([ni[i,k],len(ni)+i]);cc.extend([t,t]);val.extend([1.,float(x)])
    E=csr_matrix((val,(rr,cc)),shape=(len(ni)+len(pts),n0));eb=np.r_[[pts[i][1][k] for i,k in ni],[float(slack(p)) for p in pts]]
    # Precompute exact factor per atom per row, vectorized reuse across endpoint variables.
    ii=np.array([i for i,k,a,x in vs]);ks=np.array([k for i,k,a,x in vs]);aa=np.array([a for i,k,a,x in vs]);xx=np.array([float(x) for i,k,a,x in vs]);ww=np.array([float(w) for w in W]);rv=[];cv=[];vv=[];sc=[]
    cache={}
    for z,(key,lo,hi) in enumerate(rows):
        mid=(lo+hi)/2 if z<ne else hi;sc.append(mid);k=k_index(key)
        if key[0]=='slack':
            arr=np.array([float(m['rowfactor'](p,key[1:])*W[i]/mid) for i,p in enumerate(pts)]);inds=np.flatnonzero(ks==k);v=arr[ii[inds]]*xx[inds]
        else:
            _,ids,k,a,typ=key
            cachekey=(ids,typ)
            if cachekey not in cache:cache[cachekey]=np.array([float(T(p[1],ids)*m['fact'](p,typ)*W[i]) for i,p in enumerate(pts)])
            inds=np.flatnonzero((ks==k)&(aa==a));v=cache[cachekey][ii[inds]]/float(mid)
        ok=v!=0;inds=inds[ok];v=v[ok];rv.extend([z]*len(v));cv.extend(inds);vv.extend(v)
    A=csr_matrix((vv,(rv,cv)),shape=(m0,n0));M=vstack([hstack([A,csr_matrix(-np.ones((m0,1)))]),hstack([-A[:ne],csr_matrix(-np.ones((ne,1)))])],format='csr')
    print('rows',ne,len(sel),'variables',n0,'equalities',E.shape[0],flush=True)
    sol=linprog(np.r_[np.zeros(n0),1.],A_eq=hstack([E,csr_matrix((E.shape[0],1))]),b_eq=eb,A_ub=M,b_ub=np.r_[np.ones(m0),-np.ones(ne)],bounds=[(0,None)]*(n0+1),method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    assert sol.success,sol.message
    mu=sol.ineqlin.marginals;beta=[F(round(float((mu[i]-(mu[m0+i] if i<ne else 0))/float(sc[i]))*10**9),10**9) for i in range(m0)]
    assert all(v<=0 for v in beta[ne:]);gamma=[F(round(float(sol.eqlin.marginals[len(ni)+i]/float(w))*10**9),10**9) for i,w in enumerate(W)]
    print('LP proposal',sol.x[-1],'nonzero terms',sum(v!=0 for v in beta),flush=True)
    # Sign of row gamma chosen in verification from both ± (any real gamma gives upper support).
    doc={'J':J,'mode':mode,'terms':[(z,str(v)) for z,v in enumerate(beta) if v],'gamma':[str(v) for v in gamma]}
    json.dump(doc,open(output,'w'))
    if mode=='oldmixsel':
        # Round only the summed exponent slack, then repair the one bounded row sum exactly.
        X=[[F(0)]*len(D) for p in pts]
        for (i,k,a,x),v in zip(vs,sol.x[:-1]):X[i][k]+=x*F(round(float(v)*10**12),10**12)
        for i,p in enumerate(pts):
            for k in range(len(D)):X[i][k]=min(D[k]*p[1][k],max(F(0),X[i][k]))
            delta=slack(p)-sum(X[i])
            for k in range(len(D)):
                if delta>0:
                    t=min(delta,D[k]*p[1][k]-X[i][k]);X[i][k]+=t;delta-=t
                elif delta<0:
                    t=min(-delta,X[i][k]);X[i][k]-=t;delta+=t
            assert delta==0
        json.dump({'x':[[str(v) for v in x] for x in X]},open(output+'.primal.json','w'))


def verify(path,certificate):
    pts,W,err=data(path);obj=json.load(open(certificate));J=obj['J'];eq,sel=rowsets(J,obj['mode']);rows=eq+sel;beta=[F(0)]*len(rows)
    for z,v in obj['terms']:
        assert beta[z]==0;beta[z]=F(v)
    assert all(v<=0 for v in beta[len(eq):]);gamma=list(map(F,obj['gamma']));assert len(gamma)==len(pts)
    terms=[(key,b,lo,hi) for (key,lo,hi),b in zip(rows,beta) if b]
    target=sum(b*(lo if b>=0 else hi) for key,b,lo,hi in terms);den=sum(abs(b)*hi for key,b,lo,hi in terms)
    assert den>0
    out=[]
    for i,p in enumerate(pts):
        # Count coefficients for each cell, exponent-slack coeff shared across cells in bin.
        q=[[F(0)]*J for _ in D];z=[F(0)]*len(D)
        for key,b,lo,hi in terms:
            k=k_index(key)
            if key[0]=='slack':z[k]+=b*m['rowfactor'](p,key[1:])
            else:q[k][key[3]]+=b*rowcoef(p,key,key[3],F(0))
        def upper(g):
            ans=g*slack(p)
            for k,n in enumerate(p[1]):
                if not n:continue
                ans+=n*max(q[k][a]+(z[k]-g)*D[k]*F(a+e,J) for a in range(J) for e in [0,1])
            return ans
        out.append(min(upper(gamma[i]),upper(-gamma[i]),upper(F(0))))
    sup=sum(w*v+e*abs(v) for w,e,v in zip(W,err,out));ratio=(target-sup)/den
    print('exact target lower',float(target),'support upper',float(sup),'norm upper',float(den),'min relative error >',float(ratio),flush=True)
    return ratio

if __name__=='__main__':
    path=sys.argv[1];certificate=sys.argv[2];mode=os.getenv('MODE','submixsel');J=int(os.getenv('J','4'))
    if '--generate' in sys.argv:generate(path,J,mode,certificate)
    verify(path,certificate)
