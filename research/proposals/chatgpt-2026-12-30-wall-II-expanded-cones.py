"""Expanded base support: all 14 previously scheduled split PSD thresholds.
Constructs rational upper-cap groups and uses an exact witness verifier.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from math import comb,prod
import json,sys,os,runpy
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,hstack,vstack,eye
from scipy.linalg import qr
root=Path(__file__).resolve().parent
b0=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-expanded-base.py'))
src=b0['src'];eq=b0['eq'];d=b0['d'];a=b0['a'];b=b0['b'];K=b0['K'];L=b0['L'];U=b0['U'];nbw=b0['nbw'];old=b0['old'];mid=b0['mid']
# Deterministic, inherited finite threshold set. Other thresholds not certified.
thresholds=src['thresholds']
def groups(kind='split'):
 out=[]
 tuples=[lab[1] for lab,lo,hi in eq if lab[0]=='T']+[()]
 for ids in tuples:
  cells=src['refined'](ids);od=sum(v for j,v in ids)
  for end in [None,*range(nbw)]:
   yy=None if end is None else a+(b-a)*(end+1)/nbw
   for dc in thresholds:
    rr=[F(0)]*6;good=True
    for t,mu in cells:
     hh=src['local'](t,t+od*src['step'],yy,dc,kind)
     if hh is None:good=False;break
     for j in range(6):rr[j]+=mu*hh[j]
    if not good or rr[0]<=0:continue
    ref=min(F(1),dc,(yy-min(t for t,mu in cells))/d) if yy is not None else dc
    if ref<=0:continue
    out.append((ids,end,dc,tuple(rr),ref))
 return out
def mat(v):
 x,y,z,u,w,s=v;return np.array([[x,y,z],[y,u,w],[z,w,s]],dtype=float)
def mdat(groups,aux):
 N,G,W,R,Z,V,T,mask=aux;out=[]
 for ids,end,dc,rr,ref in groups:
  sel=np.where((T(ids)>0)&mask(dc)&(True if end is None else G<=end))[0]
  if len(sel)==0:continue
  sf=np.array([1,1/float(ref),1/float(ref*ref)])
  vv=V[sel]*sf;Rhs=mat(rr)*sf[:,None]*sf[None,:]
  sc=max(float(rr[0]),1e-12)
  out.append((ids,end,dc,rr,ref,sel,T(ids)[sel]/sc,vv,Rhs/sc,F(max(rr[0],F(1,10**12)))))
 return out
def directions(w,gs,target=0,initial=False):
 cuts=[];worst=1e99;cnt=0
 for ids,end,dc,rr,ref,sel,T,V,R,sc in gs:
  rem=R-(V.T*(T*w[sel]))@V
  eig,Q=np.linalg.eigh(rem);worst=min(worst,eig[0]);cnt+=eig[0]<-1e-9
  if eig[0]<target-1e-8 or initial:
   q=[F(round(float(z)*10**9),10**9) for z in Q[:,0]]
   p=(q[0],q[1]/ref,q[2]/ref**2)
   c=np.zeros(len(w));c[sel]=T*(V@np.array(q,dtype=float))**2
   x,y,z,u,ww,f=rr
   cap=(x*p[0]**2+2*y*p[0]*p[1]+2*z*p[0]*p[2]+u*p[1]**2+2*ww*p[1]*p[2]+f*p[2]**2)/sc
   cuts.append((eig[0],csr_matrix(c.reshape(1,-1)),(ids,end,dc,p,sc,cap)))
 return worst,cnt,cuts
def run():
 kind='both' if 'both' in sys.argv else ('proj' if 'proj' in sys.argv else 'split')
 spec=groups('split')+groups('proj') if kind=='both' else groups(kind);print('groups all',len(spec),kind,flush=True)
 # subset rich enough to destroy previous 197-point dual.
 prev=json.load(open(root/'gold-expanded-base-mid.json'))['points']
 initial=[b0['point'](p[:5]) for p in prev]
 p0=b0['makepts'](int(os.getenv('GOLD_SAMPLE','250')))
 rng=np.random.default_rng(202612301811);nmax=int(os.getenv('GOLD_MAXCOL','16000'))
 if len(p0)>nmax:
  inds=sorted(rng.choice(len(p0),nmax,replace=False));p0=[p0[i] for i in inds]
 pts=list(dict.fromkeys(initial+old+p0));pts=[p for p in pts if b0['valid'](p)]
 cuts=b0['readcuts']()
 E,A,aux=b0['matrices'](pts,cuts);g=mdat(spec,aux)
 print('columns',len(pts),'nonempty groups',len(g),'patterns',len(set((p[0],p[1]) for p in pts)),flush=True)
 # feasible starting weight vector from previous solve; then iterate all cones.
 ix={p:i for i,p in enumerate(pts)}
 w=np.zeros(len(pts))
 for row in prev:w[ix[b0['point'](row[:5])]]=float(F(row[-1]))
 seen=set(cuts);tar=0.00005
 for it in range(40):
  worst,cnt,new=directions(w,g,tar)
  print('iter',it,'worst',worst,'viol',cnt,'cuts',len(cuts),'new',len(new),flush=True)
  if worst>tar*.9:
   json.dump({'mode':kind,'points':[b0['dumppt'](pts[j])+[str(F(round(float(w[j])*10**15),10**15))] for j in np.where(w>1e-12)[0]],'worst':worst},open(root/f'gold-expanded-cones-{kind}-mid.json','w'))
   print('strict PSD witness proposed',flush=True);return
  new=sorted(new,key=lambda x:x[0])[:250]
  new=[(v,c,s) for v,c,s in new if s not in seen]
  if not new:print('no new cuts');return
  seen.update(s for v,c,s in new)
  cuts.extend(s for _,_,s in new);A=vstack([A]+[c for _,c,s in new],format='csr')
  sol=b0['LP'](E,A,cuts);print('LP',sol.success,sol.x[-1] if sol.success else sol.message,flush=True)
  if not sol.success:return
  if sol.x[-1]<0:print('negative finite grid margin, not global');return
  w=sol.x[:-1]
if __name__=='__main__':run()
