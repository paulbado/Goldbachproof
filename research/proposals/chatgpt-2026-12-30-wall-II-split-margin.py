"""Numerical margin cutting-plane pilot for split-budget threshold-adapted PSD cones, over the
continuous-lift columns of the previous sparse BASE support. No legacy
inequalities included, and no floating-point infeasibility is a proof.
Modes: split = valid split outer cap, grid = same with grid lower denominator,
proj = both the split outer cap and forbidden pair projection outer cap.
No continuum or global compatibility claim.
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
mode=sys.argv[1] if len(sys.argv)>1 else 'split'
assert mode in ('split','grid','proj')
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
     w2=hi
     # rational outward rounding, avoid huge denominators
     sc=10**18;w2=F(grid['ceil'](w2*sc),sc)
     tmp[p+(j+1)*8+q]+=w*w2
   out=tmp
 return [(p*step,w/den) for p,w in out.items()]
@lru_cache(None)
def cbounds(cut,A,dc,gridlevel):
 if cut<=0:return (F(1),F(1)) # Q=1 with exponent zero
 inter=grid['intervals'](cut,d,dc,A)
 lam=sum((grid['logb'](q/p)[0] for p,q in inter),F(0))
 lam2=sum((grid['logb'](min(q,cut/2)/p)[0] for p,q in inter if p<min(q,cut/2)),F(0))
 den=1+lam+lam2*lam2/2
 upper=prod((q/p for p,q in inter),start=F(1))
 if gridlevel and inter:
  l,u,_=grid['denom'](cut,inter,gridlevel);den=max(den,l);upper=min(upper,u)
 return F(grid['floor'](10**14/upper),10**14),F(grid['ceil'](10**14/den),10**14)
def to_raw(c,s,b):
 # symmetric centered 3x3 -> raw Gram by congruence, normalized tiny coordinates
 u=b;v=b*b/2
 A=[[F(1),F(0),F(0)],[u,b,F(0)],[v,F(0),b*b]]
 # c(1,1/1,1/2) can have cross terms after projection. Here s is 3x3.
 R=[[sum(A[i][k]*s[k][l]*A[j][l] for k in range(3) for l in range(3)) for j in range(3)] for i in range(3)]
 return (R[0][0],R[0][1],R[0][2],R[1][1],R[1][2],R[2][2])
@lru_cache(None)
def local(t,t1,yy,dc,kind):
 A=yy-t if yy is not None else None
 if A is not None and A<=0:return (F(0),)*6
 a0=min(d,dc*d,A) if A is not None else min(d,dc*d)
 C=(h-t1)/2-d/1000
 if C<=a0:return None
 B=a0/d
 levels=[C,C-a0/2,C-a0]
 gridlevel=32 if mode in ('grid','proj') else 0
 cc=[cbounds(p,A,dc,gridlevel) for p in levels]
 # centered covariance at normalized b=1, then transform to raw
 Slo=[[F(0)]*3 for _ in range(3)]
 Shi=[[F(0)]*3 for _ in range(3)]
 Slo[0][0],Shi[0][0]=cc[0]
 for i in range(1,3):
  for j in range(1,3):
   x=F(1,2)**(i+j)/(i+j);y=F(1,i+j)-x
   Slo[i][j]=x*cc[1][0]+y*cc[2][0]
   Shi[i][j]=x*cc[1][1]+y*cc[2][1]
 if kind=='split' or C<=2*a0:return to_raw(Shi[0][0],Shi,B)
 # One forbidden upper-half tiny factorial Y=binom(N_B,2).
 # Cross terms exact by nested Selberg reproducing identity; upper matrix
 # obtained by symmetric row-sum interval enclosure and Schur complement.
 mu0,mu1=grid['logb'](F(2))
 e0,e1=mu0*mu0/2,mu1*mu1/2
 y0,y1=[(m**4+4*m**3+2*m*m)/4 for m in (mu0,mu1)]
 cy=cbounds(C-2*a0,A,dc,gridlevel)
 lo=[rr+[F(0)] for rr in Slo]+[[F(0)]*4]
 hi=[rr+[F(0)] for rr in Shi]+[[F(0)]*4]
 lo[0][3]=lo[3][0]=cc[0][0]*e0
 hi[0][3]=hi[3][0]=cc[0][1]*e1
 for i in range(1,3):
  j=(1-F(1,2)**i)/i
  lo[i][3]=lo[3][i]=cc[2][0]*mu0*j
  hi[i][3]=hi[3][i]=cc[2][1]*mu1*j
 lo[3][3]=cy[0]*y0;hi[3][3]=cy[1]*y1
 M=[[(lo[i][j]+hi[i][j])/2 for j in range(4)] for i in range(4)]
 for i in range(4):M[i][i]+=sum((hi[i][j]-lo[i][j])/2 for j in range(4))
 assert M[3][3]>0
 R=[[M[i][j]-M[i][3]*M[j][3]/M[3][3] for j in range(3)] for i in range(3)]
 # Round outward to keep aggregate fraction sizes small.
 m=[[F(round(x*10**14),10**14) for x in row] for row in R]
 for i in range(3):m[i][i]+=F(3,2*10**14)
 return to_raw(m[0][0],m,B)
def mat(v):
 x,y,z,u,w,s=v
 return np.array([[x,y,z],[y,u,w],[z,w,s]],dtype=float)
if __name__=='__main__':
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
    for kind in (('split','proj') if mode=='proj' else ('split',)):
     rr=[F(0)]*6;good=True
     for t,mu in cells:
      hh=local(t,t+od*step,yy,dc,kind)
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
     groups.append((ids,end,dc,sel,row[sel]/sc,v,rhs/sc,tuple(rr),ref,F(max(rr[0],F(1,10**12)))))
 print('PSD groups',len(groups),'local cache',local.cache_info(),flush=True)
 def viol(w,margin=0.,first=False):
  worst=1e100;cnt=0;cuts=[]
  for ids,end,dc,sel,T,v,R,rr,ref,sc in groups:
   rem=R-(v.T*(T*w[sel]))@v
   eig,Q=np.linalg.eigh(rem)
   worst=min(worst,eig[0])
   if eig[0]<-1e-8:cnt+=1
   if first or eig[0]<margin-1e-7:
    q=[F(round(float(z)*10**8),10**8) for z in Q[:,0]]
    p=(q[0],q[1]/ref,q[2]/ref**2)
    qc=np.array(list(map(float,q)))
    col=np.zeros(len(pts)+1);col[sel]=T*(v@qc)**2;col[-1]=1
    x,y,z,u,ww,f=rr
    cap=(x*p[0]**2+2*y*p[0]*p[1]+2*z*p[0]*p[2]+u*p[1]**2+2*ww*p[1]*p[2]+f*p[2]**2)/sc
    cuts.append((eig[0],col,float(cap),(ids,end,dc,p,sc,cap)))
  return worst,cnt,cuts
 print('prior equality-lift weights: worst residual,count',viol(weights)[:2],flush=True)
 rows=[];rhs=[];spec=[];margin=1.
 from scipy.sparse import hstack
 ME=hstack([Me,csr_matrix((len(eq),1))])
 obj=np.r_[np.zeros(len(pts)),-1.]
 for it in range(int(sys.argv[2]) if len(sys.argv)>2 else 40):
  ww,n,cc=viol(weights,margin,not it)
  print('round',it,'violated',n,'worst',ww,'LP margin',margin,'new',len(cc),flush=True)
  if not cc:break
  cc.sort(key=lambda x:x[0]);cc=cc[:1500 if not it else 500]
  rows.extend(v for _,v,_,_ in cc);rhs.extend(t for _,_,t,_ in cc);spec.extend(q for _,_,_,q in cc)
  res=linprog(obj,A_eq=ME,b_eq=mid,A_ub=csr_matrix(np.stack(rows)),b_ub=rhs,bounds=[(0,None)]*len(pts)+[(None,1)],method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
  print('LP status',res.status,res.message,'cuts',len(rows),flush=True)
  if not res.success:break
  weights=res.x[:-1];margin=res.x[-1]
  if margin<0:
   print('negative finite-cut margin, attempting exact continuous-support dual',margin,flush=True)
   break

 # Exact restricted-base continuous dual and column generation for the finite
 # set of valid outer directions. A negative result applies only to these
 # 197 base points, allowing every X2 in its full closed support interval.
 if margin<0 and res.success:
  poly0=src['polys'];zmax=src['zmax'];minimum=src['minimum']
  def cutpoly(s,i):
   ids,end,dc,p,sc,cap=s
   gg,n,ww,rr=seed[i]
   if (end is not None and gg>end) or rr/d>dc:return F(0),F(0),F(0)
   T=F(prod(comb(n[j],v) if n[j]>=v else 0 for j,v in ids))/sc
   lin=p[0]+p[1]*rr/d
   return T*lin*lin,2*T*lin*p[2],T*p[2]*p[2]
  def exactdual(res):
   den=10**10
   yy=[F(round(-float(v)*den),den) for v in res.eqlin.marginals]
   zz=[max(F(0),F(round(-float(v)*den),den)) for v in res.ineqlin.marginals]
   Y=[(j,v) for j,v in enumerate(yy) if v]
   Zz=[(j,v) for j,v in enumerate(zz) if v]
   mins=[]
   for i in range(len(seed)):
    vv=[sum(y*poly0[i][j][k] for j,y in Y) for k in range(3)]
    for j,z in Zz:
     p=cutpoly(spec[j],i)
     for k in range(3):vv[k]+=z*p[k]
    mins.append(minimum(*vv,zmax[i]))
   fix=max(F(0),-min(mins)[0])
   yy=[v+(fix if lab[0]=='mass' else 0) for v,(lab,lo,hi) in zip(yy,eq)]
   bound=sum(v*(hi if v>=0 else lo) for v,(_,lo,hi) in zip(yy,eq))+sum(v*spec[j][-1] for j,v in Zz)
   print('exact dual continuous correction',float(fix),'upper',float(bound),'nonzero cuts',len(Zz),flush=True)
   if bound<0:
    # all corrected minima >=0 because exactly one mass coefficient is 1
    assert all(v+fix>=0 for v,z in mins)
    out={'eq':[[str(lab),str(v),str(lo),str(hi)] for v,(lab,lo,hi) in zip(yy,eq) if v],
         'cuts':[[[[j,w] for j,w in spec[i][0]],spec[i][1],str(spec[i][2]),[str(z) for z in spec[i][3]],str(spec[i][4]),str(spec[i][5]),str(v)] for i,v in Zz],
         'bound':str(bound),'mode':mode}
    json.dump(out,open(root/'chatgpt-2026-12-30-wall-II-split-continuous-dual.json','w'),indent=2)
    print('CERT exact continuum over 197 base points, bound',str(bound),flush=True)
    return True,mins
   return False,mins
  # Repeated exact column generation, no claim from floating status.
  Kkeys=list(keys);seen=set(Kkeys)
  Ecols=Me.toarray().T.tolist();Ucols=np.stack(rows)[:,:-1].T.tolist()
  for it in range(12):
   ok,mins=exactdual(res)
   if ok:break
   candidates=[]
   for i,(m,z) in enumerate(mins):
    if m>=-F(1,10**9):continue
    z=min(zmax[i],max(F(0),F(round(z*10**9),10**9)))
    if (i,z) not in seen:candidates.append((i,z));seen.add((i,z))
   if not candidates:break
   for i,z in candidates:
    Kkeys.append((i,z))
    Ecols.append([float(q[0]+q[1]*z+q[2]*z*z) for q in poly0[i]])
    row=[]
    for s in spec:
     vv=cutpoly(s,i);row.append(float(vv[0]+vv[1]*z+vv[2]*z*z))
    Ucols.append(row)
   ME=hstack([csr_matrix(np.array(Ecols).T),csr_matrix((len(eq),1))])
   MU=hstack([csr_matrix(np.array(Ucols).T),csr_matrix(np.ones((len(spec),1)))])
   res=linprog(np.r_[np.zeros(len(Kkeys)),-1.],A_eq=ME,b_eq=mid,A_ub=MU,b_ub=rhs,bounds=[(0,None)]*len(Kkeys)+[(None,1)],method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
   print('continuous extension round',it,'columns',len(Kkeys),'LP status',res.status,'margin',res.x[-1] if res.success else None,flush=True)
   if not res.success or res.x[-1]>=0:break
