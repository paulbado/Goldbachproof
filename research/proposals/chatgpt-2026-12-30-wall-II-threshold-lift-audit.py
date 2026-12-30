"""Numerical cutting-plane pilot for threshold-adapted PSD cones, over the
continuous-lift columns of the previous sparse BASE support. No legacy
inequalities included, and no floating-point infeasibility is a proof.
Modes: euler = stronger sufficient compatibility cap; outer = valid
weaker necessary cap at fixed strict exponent margin.
"""
from pathlib import Path
import json, runpy, sys
from fractions import Fraction as F
from math import comb,prod
from collections import Counter
from functools import lru_cache
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
root=Path(__file__).resolve().parent
src=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-continuous-lift.py'))
data=json.load(open(root/'chatgpt-2026-12-30-wall-II-continuous-lift-witness.json'))
eq=src['eq'];polys=src['polys'];seed=src['seed'];d=src['d'];a=src['a'];b=src['b'];h=src['h'];L=src['L'];U=src['U'];nbw=5;step=d/8
grid=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-denominator-grid.py'))
mode=sys.argv[1] if len(sys.argv)>1 else 'euler'
assert mode in ('euler','outer','grid')
keys=[(i,F(z)) for i,z,w in data['columns']]
weights=np.array([float(F(w)) for i,z,w in data['columns']])
pts=[(*seed[i],z) for i,z in keys]
N=np.array([n for g,n,w,r,z in pts],dtype=int)
G=np.array([g for g,n,w,r,z in pts],dtype=int)
r=[r/d for g,n,w,r,z in pts]
X=np.array([float(x) for x in r]);Z=np.array([float(z) for g,n,w,r,z in pts]);V=np.vstack([np.ones(len(X)),X,Z]).T
C=np.array([[1,0,0],[0,1,0],[0,0,1]])
Me=csr_matrix(np.array([[float(v[0]+z*v[1]+z*z*v[2]) for v in polys[i]] for i,z in keys]).T)
mid=np.array([float((lo+hi)/2) for _,lo,hi in eq])
thresholds=sorted(set(x for x in r if 0<x<1)|{F(1)})
print('cols',len(pts),'eq',len(eq),'thresholds',len(thresholds),flush=True)
@lru_cache(None)
def refined(ids):
 out={0:F(1)}
 den=1
 for j,n in ids:
  den*=prod(range(1,n+1))
  for _ in range(n):
   tmp=Counter()
   for p,w in out.items():
    for q in range(8):
     lo,hi=grid['logb']((L[j]+(q+1)*step)/(L[j]+q*step))
     w2=lo if mode=='euler' else hi
     # rational outward rounding, avoid huge denominators
     sc=10**18;w2=F((grid['floor'] if mode=='euler' else grid['ceil'])(w2*sc),sc)
     tmp[p+(j+1)*8+q]+=w*w2
   out=tmp
 return [(p*step,w/den) for p,w in out.items()]
@lru_cache(None)
def local(t,t1,yy,dc,dc_next):
 A=yy-t if yy is not None else None
 if A is not None and A<=0:return (F(0),)*6
 a0=min(d,dc*d,A) if A is not None else min(d,dc*d)
 cut=(h-t1)/2-a0-d/1000
 if cut<=0:return None
 inter=grid['intervals'](cut,d,dc,A)
 if mode=='euler':
  c=prod((p/q for p,q in inter),start=F(1))
  # conservative continuum lower cap: a0 H monotone, c nondecreasing.
  a1=min(d,dc_next*d,A) if A is not None else min(d,dc_next*d)
  if a1>a0 and (h-t1)/2-a1-d/1000<a1:
   # exact interval interpolation; use stronger rational tangent bound.
   c*=max(a0/a1,1-F(7,8)*(a1/a0-1))
 else:
  # valid weaker necessary cap; use the certified degree-1 and degree-2
  # included cube (all factors<=cut/2); no full-denominator estimate.
  lam=sum(grid['logb'](q/p)[0] for p,q in inter)
  lam2=sum(grid['logb'](min(q,cut/2)/p)[0] for p,q in inter if p<min(q,cut/2))
  den=1+lam+lam2*lam2/2
  if mode=='grid' and inter:den=max(den,grid['denom'](cut,inter,32)[0])
  c=1/den
 B=a0/d
 return tuple(c*v for v in (F(1),B,B*B/2,3*B*B/2,5*B**3/6,B**4/2))
def mat(v):
 x,y,z,u,w,s=v
 return np.array([[x,y,z],[y,u,w],[z,w,s]],dtype=float)
groups=[]
tuples=[lab[1] for lab,lo,hi in eq if lab[0]=='T']+[()]
for ids in tuples:
 T=np.array([prod(comb(n[j],v) if n[j]>=v else 0 for j,v in ids) for n in N],dtype=float)
 cells=refined(ids);od=sum(v for j,v in ids)
 for end in [None,*range(nbw)]:
  yy=None if end is None else a+(b-a)*(end+1)/nbw
  row=T if end is None else T*(G<=end)
  for i,dc in enumerate(thresholds):
   sel=np.where((row>0)&(X<=float(dc)))[0]
   if len(sel)==0:continue
   nxt=thresholds[i+1] if i+1<len(thresholds) else dc
   rr=[F(0)]*6;good=True
   for t,mu in cells:
    hh=local(t,t+od*step,yy,dc,nxt)
    if hh is None:good=False;break
    for j in range(6):rr[j]+=mu*hh[j]
   if not good:continue
   if rr[0]==0:continue
   ref=min(F(1),dc,(yy-min(t for t,mu in cells))/d) if yy is not None else dc
   if ref<=0:continue
   sf=np.array([1,1/float(ref),1/float(ref*ref)])
   v=V[sel]*sf
   rhs=mat(rr)*sf[:,None]*sf[None,:]
   sc=max(float(rr[0]),1e-12)
   groups.append((ids,end,dc,sel,row[sel]/sc,v,rhs/sc))
print('PSD groups',len(groups),'local cache',local.cache_info(),flush=True)
def viol(w,cut=False):
 worst=0.;cnt=0;cuts=[]
 for ids,end,dc,sel,T,v,R in groups:
  rem=R-(v.T*(T*w[sel]))@v
  eig,Q=np.linalg.eigh(rem)
  if eig[0]<-1e-8:
   cnt+=1;worst=min(worst,eig[0])
   if cut:
    q=Q[:,0]
    col=np.zeros(len(pts));col[sel]=T*(v@q)**2
    cuts.append((eig[0],col,float(q@R@q)))
 return worst,cnt,cuts
print('prior equality-lift weights: worst residual,count',viol(weights)[:2],flush=True)
rows=[];rhs=[]
for it in range(int(sys.argv[2]) if len(sys.argv)>2 else 12):
 ww,n,cc=viol(weights,True)
 print('round',it,'violated',n,'worst',ww,flush=True)
 if not n:break
 cc.sort(key=lambda x:x[0])
 cc=cc[:500]
 rows.extend(v for _,v,_ in cc);rhs.extend(t for _,_,t in cc)
 res=linprog(np.zeros(len(pts)),A_eq=Me,b_eq=mid,A_ub=csr_matrix(np.stack(rows)),b_ub=rhs,bounds=(0,None),method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
 print('LP status',res.status,res.message,'cuts',len(rows),flush=True)
 if not res.success:break
 weights=res.x
