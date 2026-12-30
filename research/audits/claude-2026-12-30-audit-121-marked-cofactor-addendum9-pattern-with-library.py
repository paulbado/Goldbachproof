# Claude Code #158 Addendum 9: 6b1b7be complement-pattern companion with the comment-8215190622 Sgap patch (F2 + 7 library norms), plus a census of tightened rows.
"""Outer pattern relaxation at K=5/3 and critical constant I profile.
All eligible factorial count and tiny-prime log moments are matched EXACTLY
in coarse bins by rational interval correction of a sparse LP witness.
Other rows are outer completion/support bounds. Not continuum feasibility.
"""
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import qr
from scipy.sparse import csr_matrix,vstack
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb,prod
from collections import Counter
from functools import lru_cache
import sys
K=F(5,3); h=F(1,2); a=K-F('1.414'); b=K-F('1.295')
density=F(1000000,138159); A=F(1000,1161); C=1-A
@lru_cache(None)
def logb(r,n=24):
 assert r>=1
 z=(r-1)/(r+1)
 if r>2:
  l,u=logb(r/2,n);ll,uu=logb(F(2),n);return l+ll,u+uu
 v=2*sum((z**(2*i+1)/F(2*i+1) for i in range(n)),F(0))
 return v,v+2*z**(2*n+1)/((2*n+1)*(1-z*z))
def patterns(k,cap):
 n=[0]*k
 def rec(j,left):
  if j<0:
   yield tuple(n);return
  u=j+1
  for x in range(left//u+1):
   n[j]=x;yield from rec(j-1,left-x*u)
 yield from rec(k-1,cap)
TIGHT=[]
def run(eps,nbw=5):
 d=F(eps); q=h/d;assert q.denominator==1
 k=int(q)-1; L=[d*(j+1) for j in range(k)]; U=[l+d for l in L]
 logs=[logb(u/l) for l,u in zip(L,U)]
 def wb(g):return (K,K) if g==nbw else (a+(b-a)*g/nbw,a+(b-a)*(g+1)/nbw)
 # convex hull of polygon {(w,r): wl<=w<=wh, r>=0, minsum<=w-r<=maxsum}.
 pts=[] # group, multiplicities, total log w, tiny log R
 for g in range(nbw+1):
  wl,wh=wb(g)
  for n in patterns(k,int(wh/d)):
   mn=sum(x*l for x,l in zip(n,L));mx=sum(x*u for x,u in zip(n,U))
   for w in sorted(set([max(wl,mn),wh]+([mx] if max(wl,mn)<mx<wh else []))):
    rlo=max(F(0),w-mx);rhi=w-mn
    if rlo>rhi:continue
    pts.append((g,n,w,rlo))
    if rhi>rlo:pts.append((g,n,w,rhi))
 print('eps',eps,'S bands',nbw,'variables',len(pts),flush=True)
 N=np.array([n for _,n,_,_ in pts],dtype=np.int16); G=np.array([g for g,_,_,_ in pts],dtype=int)
 W=np.array([float(w) for _,_,w,_ in pts]); R=np.array([float(r) for _,_,_,r in pts]); isC=(G==nbw)
 # eligible tuple count moments: t_i>eps, upper sum<=1/2
 tuples=[]
 for order in range(1,int(h/U[0])+1):
  for ids in combinations_with_replacement(range(k),order):
   slo=sum(L[j] for j in ids);shi=sum(U[j] for j in ids)
   if shi>h:continue
   c=Counter(ids);lo=hi=F(1)
   for j,v in c.items():
    for _ in range(v):lo*=logs[j][0];hi*=logs[j][1]
    den=prod(range(1,v+1));lo/=den;hi/=den
   tuples.append((tuple(sorted(c.items())),slo,shi,lo,hi))
 print('eligible tuple boxes',len(tuples),flush=True)
 erows=[];eq=[]; ur=[];ub=[]
 # use rational target enclosure of width ~2e-18 in exact proof;
 # choose strict interior for inequalities wherever cap is positive.
 scale=10**18
 def enc(x,y):return F(x.numerator*scale//x.denominator,scale), F(-(-y.numerator*scale//y.denominator),scale)
 def E(v,l,u,lab):
  l,u=enc(l,u);erows.append(csr_matrix(v.reshape(1,-1)));eq.append((lab,l,u))
 def B(v,cap,lab):
  # cap chosen rationally outward for necessary rows
  ur.append(csr_matrix(v.reshape(1,-1)));ub.append((lab,cap))
 for g in range(nbw+1):
  target=C if g==nbw else A/nbw;v=(G==g).astype(float)
  E(v,target,target,('mass',g))
  if g!=nbw:
   wl,wh=wb(g);E(v*W,target*(wl+wh)/2,target*(wl+wh)/2,('W',g))
 E(R,d,d,('R',))
 allfx=[np.array([comb(n,j) if n>=j else 0 for n in range(int(K/d)+1)],dtype=np.float64) for j in range(1,int(h/U[0])+1)]
 for ids,sl,sh,mu0,mu1 in tuples:
  T=np.ones(len(pts))
  for j,v in ids:T*=allfx[v-1][N[:,j]]
  E(T,mu0,mu1,('T',ids))
  if sh+d<=h:E(T*R,d*mu0,d*mu1,('RT',ids))
  l=np.zeros(len(pts));u=np.zeros(len(pts));cc=dict(ids)
  for j in range(k):
   n=N[:,j].astype(float)-cc.get(j,0)
   if L[j]>h-sl:l+=float(L[j])*n
   if U[j]>h-sh:u+=float(U[j])*n
  if d>h-sh:u+=R
  vl=T*np.where(isC,l,float(K)-W);vu=T*np.where(isC,u,float(K)-W)
  # H completion uses actual target between mu0 and mu1. Enforce
  # conservatively against both sides of the target uncertainty.
  B(vl,(K-h)*mu0,('Hlo',ids));B(-vu,-(K-h)*mu1,('Hhi',ids))
  # S-only all-role forbidden-gap upper bound; no assumption of canonical marks.
  if sl<b:
   alpha=b-sl;beta=(h-sl)/2
   Fhi=F(1) if beta<=alpha else 1/(1+logb(beta/alpha)[0])
   rr=beta/alpha
   if rr>1:
    gl,gu=[1+x for x in logb(rr)]
    ml,mu_=logb(min(F(2),rr))
    Fhi=min(Fhi,1/gl-ml**2/(gu**2*(mu_**2+4*mu_+2)))
   LIB=[('1.1','.848323527213'),('1.2','.726423525469'),('1.5','.596673680315'),('2','.479139235898'),('3','.357334868398'),('4','.291048012904'),('10','.164275125196')]
   Fold=F(1) if beta<=alpha else 1/(1+logb(beta/alpha)[0])
   Fhi=min([Fhi]+[F(v) for r,v in LIB if F(r)<rr])
   if Fhi<Fold: TIGHT.append((float(sl),float(Fold),float(Fhi)))
   B(T*(~isC),mu1*Fhi,('Sgap',ids))
  # Switched harmonic tuple envelope, by w band, with support sum t<=w.
  for g in range(nbw):
   wl,wh=wb(g);x=max(wl,sl)
   if x>=wh:continue
   z=2*logb((h-x)/(h-wh))[1]
   B(T*(G==g),mu1*z,('Senv',ids,g))
 Me=vstack(erows,format='csr');Mu=vstack(ur,format='csr')
 print('tightened Sgap rows',len(TIGHT),TIGHT[:3],flush=True)
 print('eq',Me.shape,'ineq',Mu.shape,'nnz',Me.nnz+Mu.nnz,flush=True)
 # Find witness with strict slack on upper rows.
 # The equality targets are analytic (log products); their tiny uncertainty
 # is eliminated by exact interval linear solve below.
 mid=np.array([float((lo+hi)/2) for _,lo,hi in eq]); caps=np.array([float(v) for _,v in ub])
 guard=1e-8
 ans=linprog(np.zeros(len(pts)),A_eq=Me,b_eq=mid,A_ub=Mu,b_ub=caps-guard,bounds=(0,None),method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
 print('success',ans.success,ans.message,flush=True)
 if not ans.success:return
 # exact coefficients rebuilt using rational endpoints and integer combinations
 def coef(lab,pt):
  g,n,w,r=pt; typ=lab[0]
  if typ=='mass':return F(g==lab[1])
  if typ=='W':return w*F(g==lab[1])
  if typ=='R':return r
  ids=lab[1];T=prod(comb(n[j],v) if n[j]>=v else 0 for j,v in ids)
  if not T:return F(0)
  if typ=='T':return F(T)
  if typ=='RT':return T*r
  if typ=='Sgap':return F(T*(g!=nbw))
  if typ=='Senv':return F(T*(g==lab[2]))
  sl=sum(L[j]*v for j,v in ids);sh=sum(U[j]*v for j,v in ids);cc=dict(ids)
  if g==nbw:
   ll=sum((n[j]-cc.get(j,0))*L[j] for j in range(k) if L[j]>h-sl)
   uu=sum((n[j]-cc.get(j,0))*U[j] for j in range(k) if U[j]>h-sh)+(r if d>h-sh else 0)
  else:ll=uu=K-w
  return T*(ll if typ=='Hlo' else -uu)
 # Find full row rank square basis inside the positive support.
 nz=np.flatnonzero(ans.x>1e-11); nrow=len(eq)
 print('support',len(nz),'eq rows',nrow,flush=True)
 _,rr,piv=qr(Me[:,nz].toarray(),pivoting=True,mode='economic')
 if len(nz)<nrow or abs(rr[nrow-1,nrow-1])<1e-10:
  print('rank failure; no exact witness claim',flush=True);return
 basis=nz[piv[:nrow]]
 # rational inverse (not using float optimum or float equalities)
 import sympy as sp
 Bmat=sp.Matrix([[sp.Rational(coef(lab,pts[j])) for j in basis] for lab,_,_ in eq])
 Bi=Bmat.inv()
 inv=[[F(x) for x in row] for row in Bi.tolist()]
 S=10**13; wts={int(j):F(round(float(ans.x[j])*S),S) for j in nz}
 delta=[]; radius=[]
 for lab,lo,hi in eq:
  p=sum(wts[int(j)]*coef(lab,pts[j]) for j in nz)
  delta.append((lo+hi)/2-p);radius.append((hi-lo)/2)
 rad={int(j):F(0) for j in nz}
 for ii,j in enumerate(basis):
  wts[int(j)]+=sum(x*y for x,y in zip(inv[ii],delta))
  rad[int(j)]=sum(abs(x)*y for x,y in zip(inv[ii],radius))
 margin=min(wts[j]-rad[j] for j in wts)
 print('min exact positivity margin',float(margin),flush=True)
 assert margin>=0
 # Verify correction really matches the midpoint, radius proof for all analytic targets.
 assert all(sum(wts[int(j)]*coef(lab,pts[j]) for j in nz)==(lo+hi)/2 for lab,lo,hi in eq)
 umax=F(0); slack=None; audited=0
 for lab,cv in ub:
  val=sum(wts[int(j)]*coef(lab,pts[j])+rad[int(j)]*abs(coef(lab,pts[j])) for j in nz)
  if slack is None or cv-val<slack:slack=cv-val
  assert val<=cv,(lab,float(val-cv))
  audited+=1
 print('CERT exact analytic equality targets in intervals, all weights nonnegative, inequalities',audited,'min slack',float(slack),flush=True)
 return True
if __name__=='__main__':
 for eps in sys.argv[1:] or ['.05']:run(eps)
