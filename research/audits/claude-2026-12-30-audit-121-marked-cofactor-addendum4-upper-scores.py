# Claude Code #158 Addendum 4: 76af3ad companion patched so mandatory residual scores use box-wise UPPER bounds (feasibility direction); prints tight-row census and global score usage.
"""Coupled mark-incidence and mandatory residual-log INNER relaxation.
Run with Python 3, NumPy, SciPy; .0015 is faster (default).
A floating LP proposes masses; integer inequalities verify the rounded
witness, NOT the LP optimality. No claim about arithmetic incidences.
Use .001 for the stronger certificate, requiring more memory and time.
"""
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from fractions import Fraction as F
from functools import lru_cache
from math import ceil,floor
S=10**12;Q=6000000
def ix(a):
 x=F(a)*Q;assert x.denominator==1;return int(x)
def cd(a,b):return -(-a//b)
def rawlog(r,n=14):
 z=(r-1)/(r+1)
 lo=2*sum((z**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
 return lo,lo+2*z**(2*n+1)/((2*n+1)*(1-z*z))
ln2=rawlog(F(2))
@lru_cache(None)
def logb(r):
 k=0
 while r>2:r/=2;k+=1
 l,h=rawlog(r)
 return floor(S*(l+k*ln2[0])),ceil(S*(h+k*ln2[1]))
# table on [0,3], rho monotone.
RL=[S]*1001;RU=[S]*1001;JL=JU=0
for i in range(1001,3001):
 z=F(i,1000);l,h=logb(z)
 if i>2000:
  lprev,_=logb(z-F(1001,1000)); _,hnow=logb(z-1)
  # left value evaluated at y=z-.001, y-1=z-1.001
  JL+=floor(F(lprev,1000)/(z-F(1,1000)))
  JU+=ceil(F(hnow,1000)/z)
 RL.append(max(0,S-h+JL));RU.append(min(S,max(0,S-l+JU)))
def rhoL(u,v):
 if u<=v:return S
 if u>3*v:return 0
 return RL[cd(1000*u,v)]
def rhoU(u,v):
 if u<=v:return S
 if u>=3*v:return RU[3000]
 return RU[1000*u//v]
def cells(a,b,h):
 while a<b:e=min(a+h,b);yield a,e;a=e
K=ix(F(5,3));a=K-ix('1.414');b=K-ix('1.295');c=ix(F(5,24));c0=ix('.13');eps=ix('.02');half=ix('.5')
def Fu(tl,th,t2l=None):
 # lower F for variable t, alpha=min(b-t,t2), beta=max
 alpha=min(b-th,tl if t2l is None else t2l)
 beta=F(half-tl,2)
 if alpha<=0:return 0
 if alpha>=beta:return S
 loghi=logb(beta/alpha)[1]
 return S*S//(S+loghi)
# all values below in integer fixed precision, normalized count masses
def run(mesh):
 step=ix(mesh)
 wcell=list(cells(a,b,step))
 # include cutoffs exactly
 base=list(cells(eps,c//2,step))+list(cells(c//2,c0,step))+list(cells(c0,c,step))+list(cells(c,b,step))
 tcell=[t for t in base if t[0]>=c//2]
 tc2=[t for t in base if t[1]<=c]
 tc2fine=list(cells(eps,c,step//2))
 # exact upper conditional canonical harmonic fraction C(w,t1)
 # for fixed t1 in [tl,th] and w in [wl,wh].
 def C_U(wl,wh,tl,th):
  L=max(eps,c-th,(wl-th)//3); H=min(th,wh-tl,c)
  if L>=H:return 0
  z=0
  for u,v in tc2fine:
   l,h=max(L,u),min(H,v)
   if l<h:z+=cd(rhoU(wl-th-h,h)*(h-l),l)
  return z
 # variables: cell mass x in scaled count units; exact rational capacities lower.
 # constraints: per w total >= f*width; per t1 +/- full; per tuple +/-
 # helper rows (a integer coeff /Q when weighted, otherwise coeff=1)
 rr=[];cc=[];vv=[];rhs=[]; bounds=[]; meta=[]
 # store exact constraints in parallel, rational weights s_mean encoded with denominator 2Q.
 rowids={}
 def row(key,r):
  if key not in rowids:rowids[key]=len(rhs);rhs.append(int(r))
  else:assert rhs[rowids[key]]==r
  return rowids[key]
 def add(r,j,v):rr.append(r);cc.append(j);vv.append(v)
 def marked_row(t1,t2=None):
  tl,th=t1
  if t2 is None:
   # large prime mark: alpha=b-t for t1>=c, middle min(t,b-t)
   if tl>=c: f=Fu(tl,th, b) # min(b-th,b)
   else:f=Fu(tl,th)
   cnt=f*(th-tl)//th
   weight=S*(K-half)*(th-tl)//(Q*th)
   return row(('t',t1,'count'),cnt),row(('t',t1,'weight'),weight)
  ul,uh=t2
  f=Fu(tl+ul,th+uh,ul)
  cnt=f*(th-tl)*(uh-ul)//(th*uh)
  weight=S*(K-half)*(th-tl)*(uh-ul)//(Q*th*uh)
  return row(('d',t1,t2,'count'),cnt),row(('d',t1,t2,'weight'),weight)
 def allprime(t):
  tl,th=t
  f=Fu(tl,th,b)
  cnt=f*(th-tl)//th
  weight=S*(K-half)*(th-tl)//(Q*th)
  return row(('any',t,'count'),cnt),row(('any',t,'weight'),weight)
 cutoffs=sorted(set(ix(z) for z in ['.02','.04','.06','.08','.10','.12','.13','.15','.18','.20',F(5,24),'.23','.25','.28','.30','.33','.35',F(b,Q)]))
 vcuts=set(ix(z) for z in ['.04','.08','.12','.15','.18','.20','.23','.25'])
 # Each prefix and suffix score is a pointwise mandatory lower bound,
 # averaged exactly over the whole box (not a realization of residual factors).
 def addvar(wi,cap,t1=None,t2=None):
  if cap<=0:return
  wl,wh=wcell[wi]; j=len(bounds)
  bounds.append(int(cap));meta.append((wi,t1,t2))
  add(wi,j,-2*Q)
  wg=2*K-wl-wh
  if t1 is not None and t1[0]>=c0:
   r1,r2=marked_row(t1)
   add(r1,j,2*Q);add(r2,j,wg)
  if t2 is not None:
   r1,r2=marked_row(t1,t2)
   add(r1,j,2*Q);add(r2,j,wg)
  marks=[t for t in (t1,t2) if t is not None]
  for t in marks:
   r1,r2=allprime(t)
   add(r1,j,2*Q);add(r2,j,wg)
  residual=wl+wh-sum(l+h for l,h in marks)
  assert residual>=0
  # CLAUDE PATCH: coefficients are UPPER bounds of the mandatory scores on the whole box.
  # rmax lower bound -> residual included whenever it could be included somewhere in the box.
  rmin=min((marks[-1][0] if marks else c0), max(0,wl-sum(h for l,h in marks)))
  for t in marks:
   tl,th=t
   wt=wl+wh-2*tl
   if wt:add(row(('condtotal',t),S*(half-th)*(th-tl)//(Q*th)),j,wt)
   for z in vcuts:
    if th+z>=half:continue
    lo=sum(2*h for l,h in marks if (l,h)!=t and l<z)
    if rmin<=z:lo+=residual+th-tl+sum(h-l for l,h in marks if (l,h)!=t)
    if lo:add(row(('condprefix',t,z),S*z*(th-tl)//(Q*th)),j,lo)
  for z in cutoffs:
   lo=sum(2*h for l,h in marks if l<z)
   hi=sum(2*h for l,h in marks if h>z)
   if rmin<=z:lo+=2*(wh-sum(l for l,h in marks))
   if lo:add(row(('prefix',z),S*z//Q),j,lo)
   if hi:add(row(('suffix',z),S*(half-z)//Q),j,hi)
   if z in vcuts:
    llup=sum(h for l,h in marks if l<z)
    if rmin<=z:llup+=max(0,wh-sum(l for l,h in marks))
    uulow=wl-sum(h for l,h in marks if h>z)
    for lam in (z//2,z,3*z//2):
     d=max(0,llup-lam,lam-uulow)
     vv0=-(-2*d*d//Q)
     rhs0=S*(z*z+2*(z-lam)**2)//(2*Q*Q)
     if vv0:add(row(('square',z,lam),rhs0),j,vv0)
 for i in range(len(wcell)):row(('w',i),0)
 for i,(wl,wh) in enumerate(wcell):
  wd=wh-wl
  # v very smooth noncanonical, remove entire potential composite class
  vc=0
  for tl,th in tcell:
   if tl>=c0:break
   vc+=cd(C_U(wl,wh,tl,th)*(th-tl),tl)
  vleft=max(0,rhoL(wh,c0)-vc)
  addvar(i,2*vleft*wd//(half-wl))
  for t1 in tcell:
   tl,th=t1;td=th-tl
   if tl>=c:
    if th<=wl:addvar(i,2*S*wd*td//((half-wl)*th),t1)
    continue
   # middle noncanonical complement
   if tl>=c0:
    mleft=max(0,rhoL(wh-tl,tl)-C_U(wl,wh,tl,th))
    addvar(i,2*mleft*wd*td//((half-wl)*th),t1)
   # canonical extended class; use only boxes entirely in support
   for t2 in tc2:
    ul,uh=t2;ud=uh-ul
    if uh>tl or tl+ul<=c or th+uh>wl or wh>tl+3*ul:continue
    rL=rhoL(wh-tl-ul,ul)
    addvar(i,2*rL*wd*td*ud//((half-wl)*th*uh),t1,t2)
 # normalized mass variables, final variable f = uniform density.
 nv=len(bounds);nw=len(wcell)
 # choose candidate f by LP maximize f; cap w rows -sum x + f*width <=0
 for i,(wl,wh) in enumerate(wcell): add(i,nv,2*(wh-wl))
 print('mesh',mesh,'vars',nv,'rows',len(rhs),flush=True)
 mat=coo_matrix((np.array(vv,dtype=np.float64)/(2*Q),(rr,cc)),shape=(len(rhs),nv+1)).tocsr()
 obj=np.zeros(nv+1);obj[-1]=-1
 ans=linprog(obj,A_ub=mat,b_ub=np.array(rhs,dtype=np.float64)/S,bounds=[(0,x/S) for x in bounds]+[(0,20)],method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
 print('success',ans.success,ans.message, 'uniform capacity',ans.x[-1] if ans.success else None,flush=True)
 assert ans.success, ans.message
 from collections import Counter
 kinds={v:k for k,v in rowids.items()}
 act=mat@ans.x; bb=np.array(rhs,dtype=np.float64)/S
 tight=Counter(kinds[r][0] for r in range(nw,len(rhs)) if bb[r]-act[r]<=1e-7*max(1e-9,abs(bb[r])) and bb[r]>0)
 tot=Counter(kinds[r][0] for r in range(nw,len(rhs)))
 print('tight rows by type',dict(tight),'of',dict(tot),flush=True)
 for r in range(nw,len(rhs)):
  if kinds[r][0] in ('prefix','suffix','square'): print(kinds[r],'use/rhs',round(act[r]/bb[r],4) if bb[r] else None)
 # Round down for exact feasibility of positive marginals. Float tolerances are not trusted;
 # shrink to leave strict budget slack and verify all upper rows with integers.
 xx=np.minimum(np.array(bounds,dtype=np.int64),np.floor(np.maximum(0,ans.x[:-1])*S*0.999).astype(np.int64))
 # exact row accumulation
 # Correct any remaining tolerance violations monotonically, exactly.
 pos=[[] for _ in rhs]
 for r,j,v in zip(rr,cc,vv):
  if j<nv and r>=nw:pos[r].append((j,v))
 repairs=0
 for r in range(nw,len(rhs)):
  su=sum(int(xx[j])*int(v) for j,v in pos[r]); cap=rhs[r]*2*Q
  if su>cap:
   repairs+=1
   for j,v in pos[r]:xx[j]=int(xx[j])*cap//su
 assert all(sum(int(xx[j])*int(v) for j,v in pos[r])<=rhs[r]*2*Q for r in range(nw,len(rhs)))
 assert all(0<=int(x)<=y for x,y in zip(xx,bounds))
 ww=[0]*nw
 for j,(wi,t1,t2) in enumerate(meta):ww[wi]+=int(xx[j])
 print('exact tolerance repairs',repairs,flush=True)
 minf=min(F(ww[i]*Q,S*(wh-wl)) for i,(wl,wh) in enumerate(wcell))
 print('CERT uniform capacity',float(minf),'minimum exact',minf,flush=True)
 # Conservative certified capacities, exact comparison not float formatting.
 # No presumption that the old target survives.
 # At the limiting height the exact global log budget can be saturated.
 critical=(F(5,3)-F(1,2))/((F('1.414')**2-F('1.295')**2)/2)
 assert critical==F(1000000,138159)
 assert critical*F('.119')==F(1000,1161)<1
 print('critical',float(critical),'survives?',bool(minf>=critical),flush=True)
 return minf
if __name__=='__main__':
 import sys
 for m in sys.argv[1:] or ['.0015']:run(m)
