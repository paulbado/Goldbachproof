"""Exact polynomial-column separation for the old 197-point base support.
No discretization of X2 in the final dual check. A restricted base support
is NOT the whole Wall II moment model.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb, prod
from collections import Counter
import ast, json, sys
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, hstack, eye
import runpy
root=Path(__file__).resolve().parent
src=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-joint-hilbert.py'))
logb=src['logb']; h=src['h']; K=src['K']; A=src['A']; C=src['C']; a=src['a']; b=src['b']; d=F(1,20); nbw=5
seed=[(int(g),tuple(n),F(w),F(r)) for g,n,w,r in json.load(open(root/'chatgpt-2026-12-30-wall-II-prior-support.json'))]
assert len(seed)==197
k=int(h/d)-1; L=[d*(j+1) for j in range(k)]; U=[l+d for l in L]
logs=[logb(u/l) for l,u in zip(L,U)]
eq=[]
scale=10**18
def E(lab,l,u=None):
 if u is None:u=l
 eq.append((lab,F(l.numerator*scale//l.denominator,scale),F(-(-u.numerator*scale//u.denominator),scale)))
for g in range(nbw+1):
 target=C if g==nbw else A/nbw
 E(('mass',g),target)
 if g!=nbw:
  wl=a+(b-a)*g/nbw;wh=a+(b-a)*(g+1)/nbw
  E(('W',g),target*(wl+wh)/2)
E(('R',),d);E(('R2',),3*d*d/2);E(('Z2',),F(1,2));E(('RZ2',),5*d/6);E(('Z22',),F(1,2))
for order in range(1,int(h/U[0])+1):
 for ids in combinations_with_replacement(range(k),order):
  sh=sum(U[j] for j in ids)
  if sh>h:continue
  c=Counter(ids);lo=hi=F(1)
  for j,v in c.items():
   lo*=logs[j][0]**v;hi*=logs[j][1]**v
   denom=prod(range(1,v+1));lo/=denom;hi/=denom
  ids=tuple(sorted(c.items()))
  E(('T',ids),lo,hi)
  if sh+d<=h:E(('RT',ids),d*lo,d*hi)
  if sh+2*d<h:E(('RT2',ids),3*d*d*lo/2,3*d*d*hi/2)
  if sh+d<h:E(('TZ2',ids),lo/2,hi/2)
  if sh+2*d<h:
   E(('TRZ2',ids),5*d*lo/6,5*d*hi/6);E(('TZ22',ids),lo/2,hi/2)
assert len(eq)==149
def poly(lab,pt):
 g,n,w,r=pt;typ=lab[0]
 if typ=='mass':return (F(g==lab[1]),F(0),F(0))
 if typ=='W':return (w*F(g==lab[1]),F(0),F(0))
 if typ=='R':return (r,F(0),F(0))
 if typ=='R2':return (r*r,F(0),F(0))
 if typ=='Z2':return (F(0),F(1),F(0))
 if typ=='RZ2':return (F(0),r,F(0))
 if typ=='Z22':return (F(0),F(0),F(1))
 T=prod(comb(n[j],v) if n[j]>=v else 0 for j,v in lab[1])
 return tuple(T*z for z in {'T':(F(1),F(0),F(0)),'RT':(r,F(0),F(0)),'RT2':(r*r,F(0),F(0)),'TZ2':(F(0),F(1),F(0)),'TRZ2':(F(0),r,F(0)),'TZ22':(F(0),F(0),F(1))}[typ])
polys=[[poly(lab,p) for lab,_,_ in eq] for p in seed]
zmax=[F((r/d)//1)+(r/d-(r/d)//1)**2 for g,n,w,r in seed]
# Proof: by moving mass from a smaller interior component to a larger one
# until one is 0 or 1, the sum of squares increases. Thus max is floor x+
# (x-floor x)^2. Lower endpoint 0 is a relaxation (infimum).
def minimum(a,b,c,M):
 cand=[(a,F(0)),(a+b*M+c*M*M,M)]
 if c>0 and 0<-b/(2*c)<M:
  z=-b/(2*c);cand.append((a+b*z+c*z*z,z))
 return min(cand)
def dualmin(y):
 out=[]
 for ps,M in zip(polys,zmax):
  p=[sum(v*pp[j] for v,pp in zip(y,ps) if v and pp[j]) for j in range(3)]
  out.append(minimum(*p,M))
 return out
def upper(y):
 return sum(v*(hi if v>=0 else lo) for v,(_,lo,hi) in zip(y,eq))
def readdual(path):
 data=json.load(open(path));ds={ast.literal_eval(lab):(F(y),F(lo),F(hi)) for lab,y,lo,hi in data}
 assert len(ds)==len(data)
 target={lab:(lo,hi) for lab,lo,hi in eq}
 assert all(target[lab]==(lo,hi) for lab,(_,lo,hi) in ds.items())
 return [ds.get(lab,(F(0),lo,hi))[0] for lab,lo,hi in eq]
def save(path,y):
 json.dump([[str(lab),str(v),str(lo),str(hi)] for v,(lab,lo,hi) in zip(y,eq) if v],open(path,'w'))
def certify(keys,W,basis):
 nr=len(eq)
 def col(j):
  i,z=keys[j];return [v[0]+z*v[1]+z*z*v[2] for v in polys[i]]
 dif=[(lo+hi)/2 for _,lo,hi in eq]
 for j,v in W.items():
  for ii,c in enumerate(col(j)):dif[ii]-=v*c
 rad=[(hi-lo)/2 for _,lo,hi in eq]
 # A rational approximate inverse M certifies existence by Neumann
 # contraction; no expensive symbolic inverse is needed. All matrix
 # products below are exact and weighted by the positive base weights.
 Bcols=[col(j) for j in basis]
 Bfloat=np.array(Bcols,dtype=float).T
 V=np.linalg.inv(Bfloat)
 S=10**14
 M=[[F(round(float(v)*S),S) for v in rr] for rr in V]
 rho=F(0);beta=F(0)
 nonzero=[[(i,v) for i,v in enumerate(cc) if v] for cc in Bcols]
 for ii,j in enumerate(basis):
  mi=M[ii]
  error=sum(abs(F(ii==kk)-sum(mi[i]*v for i,v in cc))*W[k] for kk,(k,cc) in enumerate(zip(basis,nonzero)))/W[j]
  rho=max(rho,error)
  rhs=(abs(sum(v*q for v,q in zip(mi,dif)))+sum(abs(v)*q for v,q in zip(mi,rad)))/W[j]
  beta=max(beta,rhs)
 print('exact weighted contraction rho',float(rho),'beta',float(beta),flush=True)
 if rho>=1 or beta>=1-rho:return None
 ratio=beta/(1-rho)
 margin=min(W[j]*(1-ratio) if j in basis else W[j] for j in W)
 assert margin>0
 print('positive margin for every right hand side in analytic box',float(margin),flush=True)
 return rho,beta,margin
if __name__=='__main__':
 if len(sys.argv)>1 and sys.argv[1]=='verify-witness':
  data=json.load(open(sys.argv[2]));keys=[(i,F(z)) for i,z,w in data['columns']]
  W={j:F(w) for j,(i,z,w) in enumerate(data['columns'])};basis=data['basis']
  assert len(basis)==len(eq) and len(set(basis))==len(eq) and all(0<=j<len(keys) for j in basis)
  assert all(0<=i<len(seed) and 0<z<=zmax[i] and W[j]>0 for j,(i,z) in enumerate(keys))
  assert certify(keys,W,basis) is not None
  print('VERIFIED EQUALITY-ONLY continuous lift')
  sys.exit(0)
 if len(sys.argv)>1 and sys.argv[1]=='verify':
  y=readdual(sys.argv[2]);m=min(dualmin(y))[0];u=upper(y)
  print('verified continuum min',m,'target upper',u,float(u));assert m>=0 and u<0
  sys.exit(0)
 old=readdual(root/'chatgpt-2026-12-30-wall-II-prior-lift-dual.json')
 prior=dualmin(old)
 print('previous discrete dual: min over continuum',float(min(prior)[0]), 'target upper',float(upper(old)),flush=True)
 fpolys=np.asarray(polys,dtype=float)
 # add exact stationary minimizers of a rounded dual, then re-solve phase-I
 pts=[(i,z) for i,p in enumerate(seed) for z in sorted(set([F(0),*src['tiny_z'](p[3]/d)]))]
 cols=[];seen=set(); keys=[]
 def add(i,z):
  # keep positive realizable z; approximate new vertices by rational values
  if z<=0:
   x=seed[i][3]/d
   z=x*x/((-(-x.numerator//x.denominator))*1024)
  else:
   z=min(zmax[i],F(round(z*10**8),10**8))
   if z==0:z=min(zmax[i],F(1,10**8))
  assert 0<z<=zmax[i]
  if (i,z) in seen:return
  seen.add((i,z));keys.append((i,z));f=float(z);cols.append(fpolys[i,:,0]+f*fpolys[i,:,1]+f*f*fpolys[i,:,2])
 for i,z in pts:add(i,z)
 nr=len(eq);I=eye(nr,format='csr')
 mid=np.array([float((lo+hi)/2) for _,lo,hi in eq])
 for it in range(40):
  X=csr_matrix(np.stack(cols,axis=1))
  res=linprog(np.r_[np.zeros(len(cols)),np.ones(2*nr)],A_eq=hstack([X,I,-I]),b_eq=mid,bounds=(0,None),method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
  if not res.success:print('solver',res.message);break
  y=[F(round(-float(v)*10**11),10**11) for v in res.eqlin.marginals]
  mins=dualmin(y);eps=max(F(0),-min(mins)[0]);u=upper(y)
  print('iteration',it,'columns',len(cols),'phaseI',res.fun,'min',float(-eps),'target',float(u),'corrected',float(u+eps),flush=True)
  # mass rows sum to one; add common correction and check every quadratic
  Y=[v+(eps if lab[0]=='mass' else 0) for v,(lab,lo,hi) in zip(y,eq)]
  U=upper(Y)
  if U<0:
   assert min(dualmin(Y))[0]>=0
   print('EXACT continuous dual',U,float(U),flush=True)
   save(root/'chatgpt-2026-12-30-wall-II-continuous-lift-dual.json',Y);break
  if res.fun<1e-10:
   print('phase I zero; attempting interior equality certificate',flush=True)
   nc=len(cols); X=csr_matrix(np.stack(cols,axis=1))
   res2=linprog(np.r_[np.zeros(nc),-1],A_eq=hstack([X,csr_matrix((nr,1))]),b_eq=mid,
    A_ub=hstack([-eye(nc,format='csr'),csr_matrix(np.ones((nc,1)))]),b_ub=np.zeros(nc),
    bounds=(0,None),method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
   print('strictly positive weight search',res2.success,(-res2.fun if res2.success else res2.message),flush=True)
   if not res2.success:break
   from scipy.linalg import qr
   import sympy as sp
   wv=res2.x[:-1];nz=np.where(wv>1e-12)[0]
   M=X[:,nz].toarray();M=M/np.maximum(np.linalg.norm(M,axis=1),1e-30)[:,None]
   _,rr,piv=qr(M,pivoting=True,mode='economic')
   print('rank diagnostic',len(nz),np.count_nonzero(abs(np.diag(rr))>1e-12),flush=True)
   if len(nz)<nr or abs(rr[nr-1,nr-1])<1e-12:break
   basis=[int(j) for j in nz[piv[:nr]]]
   def col(j):
    i,z=keys[j];return [v[0]+z*v[1]+z*z*v[2] for v in polys[i]]
   W={int(j):F(round(float(wv[j])*10**15),10**15) for j in nz}
   dif=[(lo+hi)/2 for _,lo,hi in eq]
   for j,v in W.items():
    for ii,c in enumerate(col(j)):dif[ii]-=v*c
   rad=[(hi-lo)/2 for _,lo,hi in eq]
   cert=certify(keys,W,basis)
   if cert is None:break
   rho,beta,margin=cert
   out={'columns':[[keys[j][0],str(keys[j][1]),str(W[j])] for j in W],
        'basis':[list(W).index(j) for j in basis],
        'rho':str(rho),'beta':str(beta),'margin':str(margin)}
   json.dump(out,open(root/'chatgpt-2026-12-30-wall-II-continuous-lift-witness.json','w'),separators=(',',':'))
   print('CERT exact continuous lift of prior BASE support for EQUALITIES only; not unchanged weights',len(W),flush=True)
   break
  n=len(cols)
  for i,(v,z) in enumerate(mins):
   if v<-F(1,10**10):add(i,z)
  if len(cols)==n:print('no new columns');break
