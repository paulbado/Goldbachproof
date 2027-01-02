"""Actual marked-row scalar bound using nested Selberg kernels and forbidden
tiny factorial monomials. Exact rational norm check, no assumed optimizer.
Integrates with the certified previous marked-row envelope.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations_with_replacement
from collections import Counter
from math import factorial,prod
from functools import lru_cache
import json,runpy,sys
import numpy as np
root=Path(__file__).resolve().parent
g=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-denominator-grid.py'))
old=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-forbidden-polynomial.py'))
S=10**14
def enc(l,h):return F(g['floor'](l*S),S),F(g['ceil'](h*S),S)
def mul(x,y):return x[0]*y[0],x[1]*y[1]
def plus(x,y):return x[0]+y[0],x[1]+y[1]
def powi(x,k):return x[0]**k,x[1]**k
def scale(x,c):return x[0]*c,x[1]*c
@lru_cache(None)
def c(L):
 if L<=1:return (F(1),F(1))
 lo,hi,_=g['denom'](L,[(F(1),L)],256)
 return enc(1/hi,1/lo)
class Library:
 def __init__(self,k,degree):
  self.k=k;self.deg=degree;edges=[F(j,k) for j in range(k+1)]
  self.means=[None]+[enc(*g['logb'](edges[j+1]/edges[j])) for j in range(1,k)]
  self.marks=[((0,)*k,F(0))]
  for o in range(2,degree+1):
   for ix in combinations_with_replacement(range(1,k),o):
    if sum(edges[j] for j in ix)<1:continue
    cc=Counter(ix)
    self.marks.append((tuple(cc.get(j,0) for j in range(k)),sum(edges[j+1] for j in ix)))
  # moment matrix independent of R; lazily cached.
 @lru_cache(None)
 def em(self,j,u,w):
  if not u+w:return F(1),F(1)
  m=self.means[j];s=(F(0),F(0))
  for r in range(min(u,w)+1):
   s=plus(s,scale(powi(m,u+w-r),F(1,factorial(r)*factorial(u-r)*factorial(w-r))))
  return s
 @lru_cache(None)
 def ep(self,i,j):
  e=self.marks[i][0];f=self.marks[j][0];r=(F(1),F(1))
  for k,(u,v) in enumerate(zip(e,f)):
   if u+v:r=mul(r,self.em(k,u,v))
  return enc(*r)
 def cert(self,R):
  ids=[i for i,(e,u) in enumerate(self.marks) if u<=R]
  n=len(ids)
  G=[[(F(0),F(0)) for j in ids] for i in ids]
  for ii,i in enumerate(ids):
   for jj in range(ii+1):
    j=ids[jj]
    # reproducing kernel cross E Q_L Q_M = c(max(L,M))
    z=R-min(self.marks[i][1],self.marks[j][1])
    G[ii][jj]=G[jj][ii]=enc(*mul(c(z),self.ep(i,j)))
  H=np.array([[float((l+h)/2) for l,h in row] for row in G])
  d=np.sqrt(np.diag(H));Hs=H/d[:,None]/d[None,:];e=np.zeros(n);e[0]=1
  try:q=np.linalg.solve(Hs,e/d)/d
  except np.linalg.LinAlgError:q=np.linalg.lstsq(Hs,e/d,rcond=1e-12)[0]/d
  q/=q[0];Q=[F(round(float(v)*10**9),10**9) for v in q];Q[0]=F(1)
  cap=sum(max(l*Q[i]*Q[j],h*Q[i]*Q[j]) for i,row in enumerate(G) for j,(l,h) in enumerate(row))
  return F(g['ceil'](cap*10**12),10**12),n
def tables():
 lib=Library(8,4)
 prior_file=root/'forbidden-poly-table.json'
 if prior_file.exists():previous={F(k):F(v) for k,v in json.load(open(prior_file)).items()}
 else:previous={F(k):F(v[0]) for k,v in json.load(open(root/'chatgpt-2026-12-30-wall-II-marked-budget-table.json')).items()}
 Rs=old['Rvals']
 tab={}
 for R in Rs:
  cap,n=lib.cert(R)
  oldcap=previous[R]
  tab[str(R)]=[str(oldcap),str(cap)]
  print('R',str(R),'size',n,'previous',float(oldcap),'new',float(cap),'improvement',float(oldcap-cap),flush=True)
  json.dump(tab,open(root/'chatgpt-2026-12-30-wall-II-marked-budget-table.json','w'),indent=2)
def integrate():
 tab=json.load(open(root/'chatgpt-2026-12-30-wall-II-marked-budget-table.json'))
 prev=[(F(k),F(v[0])) for k,v in tab.items()]
 new=[(F(k),min(F(v[0]),F(v[1]))) for k,v in tab.items()]
 assert len(prev)==len(old['Rvals'])
 # Prove exact CONTINUUM nonbinding of every improving table entry.
 # For R>=5, t>=a, so the old harmonic envelope is 2 log(2R/(2R-1)).
 for R0,cap0 in new:
  oldcap=dict(prev)[R0]
  if cap0>=oldcap:continue
  if R0<5:
   assert old['count_upper'](R0,[])<cap0
   print('smaller rounding at',R0,'dominated by old pair cap',flush=True)
   continue
  assert (old['H']-(old['K0']-old['s0']))/(2*R0-1)<old['s1']-old['s0']
  envelope=2*g['logb'](2*R0/(2*R0-1))[1]
  assert cap0>envelope
  print('new cap nonbinding at and beyond',R0,'cap-envelope slack',float(cap0-envelope),flush=True)
 for K in (old['K0'],old['K1']):
  p=old['integral'](K,prev);n=old['integral'](K,new)
  print('K',str(K),'prior',float(p),'new',float(n),'gain',float(p-n),flush=True)
  assert p>=n
 old['refined_transfer'](new)
if __name__=='__main__':
 if len(sys.argv)>1 and sys.argv[1]=='integrate':integrate()
 else:tables();integrate()
