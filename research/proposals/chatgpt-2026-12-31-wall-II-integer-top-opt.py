"""Optimize conditional top-subbin tests across parameters; finite profile diagnostics only."""
from fractions import Fraction as F
from pathlib import Path
import runpy,sys,json
from math import ceil,floor
import numpy as np
from scipy.optimize import linprog
root=Path(__file__).resolve().parent
m=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-mixed-slack-flow.py'))
f=m['f'];b0=m['b0'];j=m['j'];D=m['D'];L=m['L'];U=m['U'];d=m['d'];h=m['h'];T=b0['tupleT'];slack=m['slack']
tab={(): (F(1),F(1))}|{lab[1]:(lo,hi) for lab,lo,hi in f['eq'] if lab[0]=='T'}
fac={'1':(0,F(1)),'R':(1,d),'Z':(1,F(1,2)),'R2':(2,3*d*d/2),'RZ':(2,5*d/6),'Z2':(2,F(1,2))}
def target(k,a):
    llo,lhi=j['logb'](U[k]/L[k]);slo,shi=j['logb'](U[k]/(L[k]+a));ret=[]
    for ids,(lo,hi) in tab.items():
        c=dict(ids).get(k,0);t1=sum(U[i]*n for i,n in ids)+U[k]
        for typ,(q,z) in fac.items():
            if t1+q*d<h:
                ret.append((ids,typ,lo*(1+c/lhi)*slo*z,hi*(1+c/llo)*shi*z))
    return ret
def bounds(pts,k,a):
    ret=[]
    for p in pts:
        n=p[1];S=slack(p);B=sum(n[i]*D[i] for i in range(len(n)) if i!=k)
        lo=max(0,ceil((S-B-n[k]*a)/(D[k]-a)));hi=min(n[k],floor(S/a))
        assert lo<=hi
        ret.append((lo,hi))
    return ret
def score(pts,W,err,k,a,rows,beta):
    bd=bounds(pts,k,a);co=[]
    for p,(lo,hi) in zip(pts,bd):
        Q=sum(b*T(p[1],ids)*m['fact'](p,typ) for b,(ids,typ,_,_) in zip(beta,rows) if b)
        co.append(Q*(hi if Q>=0 else lo))
    rhs=sum(b*(lo if b>=0 else hi) for b,(ids,typ,lo,hi) in zip(beta,rows))
    den=sum(abs(b)*hi for b,(ids,typ,lo,hi) in zip(beta,rows))
    sup=sum(w*v+e*abs(v) for w,e,v in zip(W,err,co))
    return (rhs-sup)/den,rhs,co,den
def optimize(pts,W,err,k,a):
    rows=target(k,a);bd=bounds(pts,k,a)
    if not rows:return None
    M=np.array([[float(T(p[1],ids)*m['fact'](p,typ)*w/((lo+hi)/2)) for p,w in zip(pts,W)] for ids,typ,lo,hi in rows],float)
    m0=len(rows)
    sol=linprog(np.r_[np.zeros(len(W)),1.],A_ub=np.c_[np.vstack([M,-M]),-np.ones(2*m0)],b_ub=np.r_[np.ones(m0),-np.ones(m0)],bounds=bd+[(0,None)],method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    assert sol.success
    du=sol.ineqlin.marginals;beta=[F(round(float((du[i]-du[m0+i])/float((lo+hi)/2))*10**9),10**9) for i,(ids,typ,lo,hi) in enumerate(rows)]
    if not any(beta):return None
    val,rhs,coef,den=score(pts,W,err,k,a,rows,beta)
    return val,rhs,coef,den,rows,beta
if __name__=='__main__':
    A=json.load(open(sys.argv[1]));pts=[b0['point'](p[:5]) for p in A['points']];W=[F(p[-1]) for p in A['points']];err=[F(A['correction_bound'])*v if i in A['basis'] else F(0) for i,v in enumerate(W)]
    best=None
    for k in range(len(D)):
        for q in [F(1,4),F(1,2),F(3,4),F(7,8),F(15,16)]:
            a=D[k]*q;r=optimize(pts,W,err,k,a)
            if r is None:continue
            print(k,str(a),float(r[0]),sum(v!=0 for v in r[-1]),flush=True)
            if best is None or best[2][0]<r[0]:best=(k,a,r)
    k,a,r=best
    print('BEST',k,str(a),float(r[0]),flush=True)
    json.dump({'bin':k,'a':str(a),'terms':[(z,str(b)) for z,b in enumerate(r[-1]) if b]},open('integer-top-opt-best.json','w'))
