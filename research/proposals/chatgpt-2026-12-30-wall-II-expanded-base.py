"""Column support enlargement for the nested split outer conic model.
Exact witness verification is separate from floating search. No global validity
claim for a dual inferred solely from a sampled grid.
"""
from fractions import Fraction as F
from pathlib import Path
from math import comb,prod
from collections import Counter
import runpy, json, sys, ast, os
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, hstack, eye
from scipy.linalg import qr
root=Path(__file__).resolve().parent
args=sys.argv[:]
sys.argv=[args[0],'grid']
src=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-split-margin.py'))
sys.argv=args
base=src['src'];eq=base['eq'];d=src['d'];a=src['a'];b=src['b'];h=src['h'];K=base['K'];nbw=5;L=src['L'];U=src['U']
du=json.load(open(root/'chatgpt-2026-12-30-wall-II-split-continuous-dual.json'))
old=src['pts']
def wb(g):return (K,K) if g==nbw else (a+(b-a)*g/nbw,a+(b-a)*(g+1)/nbw)
def valid(pt):
 g,n,w,r,z=pt
 if not (0<=g<=nbw and len(n)==len(L) and all(v>=0 for v in n)):return False
 wl,wh=wb(g)
 mn=sum(v*l for v,l in zip(n,L));mx=sum(v*u for v,u in zip(n,U));x=r/d
 xmax=x//1+(x-x//1)**2
 return wl<=w<=wh and r>0 and mn<=w-r<=mx and 0<z<=xmax
def readcuts():
 cuts=[]
 for ids,end,dc,p,sc,cap,nu in du['cuts']:
  ids=tuple(tuple(v) for v in ids);dc=F(dc);p=tuple(map(F,p));sc=F(sc);cap=F(cap)
  cuts.append((ids,end,dc,p,sc,cap))
 return cuts
def tupleT(n,ids):
 return prod(comb(n[j],v) if n[j]>=v else 0 for j,v in ids)
def ecol(pt):
 g,n,w,r,z=pt
 return [v[0]+v[1]*z+v[2]*z*z for lab,_,_ in eq for v in [base['poly'](lab,(g,n,w,r))]]
def ucol(pt,cuts):
 g,n,w,r,z=pt;x=r/d
 return [tupleT(n,ids)*(p[0]+p[1]*x+p[2]*z)**2/sc if (end is None or g<=end) and x<=dc else F(0) for ids,end,dc,p,sc,cap in cuts]
def point(s):
 g,n,w,r,z=s;return int(g),tuple(n),F(w),F(r),F(z)
def dumppt(pt):g,n,w,r,z=pt;return [g,list(n),str(w),str(r),str(z)]
def makepts(sample=1200):
 rng=np.random.default_rng(2026123018)
 patterns=list(base['src']['patterns'](len(L),int(K/d)))
 keep=[n for n in patterns if sum(v*u for v,u in zip(n,U))>=K-6*d]
 # very large-r residual columns are allowed, but need not dominate this search
 ix=rng.choice(len(keep),min(sample,len(keep)),replace=False)
 comp=[keep[i] for i in sorted(ix)]
 # Include all complement patterns used by previous candidate.
 comp=list(dict.fromkeys(comp+[n for g,n,w,r,z in old if g==nbw]))
 pts=[]
 thresh=sorted(set(F(c[2]) for c in du['cuts'])|{F(1)})
 xs=sorted(set([F(1,80)]+thresh+[c+F(1,1000) for c in thresh]+[F(j,8) for j in range(1,25)]+[F(4),F(5),F(6)]))
 for g in range(nbw+1):
  wl,wh=wb(g)
  for n in (comp if g==nbw else base['src']['patterns'](len(L),int(wh/d))):
   mn=sum(v*l for v,l in zip(n,L));mx=sum(v*u for v,u in zip(n,U))
   rlo=max(F(1,10**9),wl-mx);rhi=wh-mn
   if rlo>rhi:continue
   rs=[rlo,rhi]+[v*d for v in xs if rlo<v*d<rhi]
   if g==nbw:
    # broad set of reciprocal tiny masses, not dozens of near duplicates
    rs=[rlo,rhi]+[v*d for v in [F(1,20),F(1,5),F(1,2),F(4,5),F(1),F(3,2),F(2),F(3),F(4)] if rlo<v*d<rhi]
   for r in sorted(set(rs)):
    x=r/d; zz=x//1+(x-x//1)**2
    wlo=max(wl,r+mn);whi=min(wh,r+mx)
    if wlo>whi:continue
    for w in sorted(set([wlo,whi])):
     for z in [zz/8,zz/2,zz]:
      pts.append((g,tuple(n),w,r,z))
 pts=list(dict.fromkeys([p for p in old if valid(p)]+pts));assert all(valid(p) for p in pts)
 return pts
def matrices(pts,cuts):
 N=np.array([n for g,n,w,r,z in pts],dtype=np.int16);G=np.array([g for g,n,w,r,z in pts])
 W=np.array([float(w) for g,n,w,r,z in pts]);R=np.array([float(r) for g,n,w,r,z in pts]);Z=np.array([float(z) for g,n,w,r,z in pts]);X=R/float(d)
 V=np.vstack([np.ones(len(X)),X,Z]).T
 # Threshold comparisons are exactly formed by rational values, not floats.
 TM={}
 def T(ids):
  if ids not in TM:
   y=np.ones(len(pts))
   for j,v in ids:
    vals=np.array([comb(n,v) if n>=v else 0 for n in range(int(K/d)+1)])
    y*=vals[N[:,j]]
   TM[ids]=y
  return TM[ids]
 Xrat=[r/d for g,n,w,r,z in pts];M={}
 def mask(dc):
  if dc not in M:M[dc]=np.array([x<=dc for x in Xrat])
  return M[dc]
 E=[]
 for lab,lo,hi in eq:
  t=lab[0]
  if t=='mass':v=(G==lab[1]).astype(float)
  elif t=='W':v=(G==lab[1])*W
  elif t in ('R','R2','Z2','RZ2','Z22'):v={'R':R,'R2':R*R,'Z2':Z,'RZ2':R*Z,'Z22':Z*Z}[t]
  else:v=T(lab[1])*{'T':1,'RT':R,'RT2':R*R,'TZ2':Z,'TRZ2':R*Z,'TZ22':Z*Z}[t]
  E.append(csr_matrix(v.reshape(1,-1)))
 from scipy.sparse import vstack
 E=vstack(E,format='csr')
 A=[]
 for ids,end,dc,p,sc,cap in cuts:
  m=mask(dc) if end is None else mask(dc)&(G<=end)
  vv=T(ids)*m*(V@np.array(p,dtype=float))**2/float(sc)
  A.append(csr_matrix(vv.reshape(1,-1)))
 A=vstack(A,format='csr')
 return E,A,(N,G,W,R,Z,V,T,mask)
mid=np.array([float((lo+hi)/2) for _,lo,hi in eq])
def LP(E,A,cuts,interior=False):
 n=E.shape[1];u=np.array([float(v[-1]) for v in cuts]);sc=np.maximum(1e-6,u)
 # common cap relative slack; no discretization dual inference
 U=hstack([A,csr_matrix(sc[:,None])],format='csr')
 return linprog(np.r_[np.zeros(n),-1.],A_eq=hstack([E,csr_matrix((len(eq),1))]),b_eq=mid,A_ub=U,b_ub=u,bounds=[(0,None)]*n+[(None,1)],method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
def search():
 pts=makepts(int(os.environ.get('GOLD_SAMPLE','1200')));cuts=readcuts();print('expanded candidate points',len(pts),'patterns',len(set((g,n) for g,n,w,r,z in pts)),flush=True)
 E,A,aux=matrices(pts,cuts)
 sol=LP(E,A,cuts);print('first LP',sol.success,sol.message,'margin',sol.x[-1] if sol.success else None,flush=True)
 if sol.success:
  nz=np.where(sol.x[:-1]>1e-12)[0]
  print('positive support',len(nz),flush=True)
  json.dump({'points':[dumppt(pts[i])+[str(F(round(float(sol.x[i])*10**15),10**15))] for i in nz],'margin':float(sol.x[-1])},open(root/'gold-expanded-base-mid.json','w'))
  # exact counterpoint to prior dual (arithmetic rational evaluation)
  y={ast.literal_eval(lab):F(v) for lab,v,lo,hi in du['eq']}
  Y=[y.get(lab,F(0)) for lab,_,_ in eq]
  nu=[F(v[-1]) for v in du['cuts']]
  cand=[]
  for i in nz:
   e=ecol(pts[i]);u=ucol(pts[i],cuts)
   v=sum(x*q for x,q in zip(Y,e))+sum(x*q for x,q in zip(nu,u))
   cand.append((v,int(i)))
  v,i=min(cand);print('prior dual exact negative on enlarged support',float(v),dumppt(pts[i]),flush=True)
  if v<0:
   json.dump({'point':dumppt(pts[i]),'old_dual_value':str(v)},open(root/'gold-expanded-base-counter.json','w'))
 return pts,cuts,E,A,aux,sol
if __name__=='__main__':search()
