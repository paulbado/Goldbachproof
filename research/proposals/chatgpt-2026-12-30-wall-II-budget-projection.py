"""Nested Selberg kernel + forbidden factorial cross-projection.
Rational upper bound of a specified score, and independent lower bound on
the continuum split-budget cap. Local test only.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations_with_replacement
from collections import Counter
from math import factorial,prod
from functools import lru_cache
import runpy,sys
import numpy as np
import sympy as sp
root=Path(__file__).resolve().parent
grid=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-denominator-grid.py'))
eta=F('.04');a=F('.016');C=F('.09946');b=a/eta
J=2
# Round all primitive intervals outward to keep computations small.
S=10**15
def enc(l,h):
 return F(grid['floor'](l*S),S),F(grid['ceil'](h*S),S)
def mul(x,y):
 v=[u*w for u in x for w in y];return min(v),max(v)
def plus(x,y):return x[0]+y[0],x[1]+y[1]
def scale(x,c):return mul(x,(c,c))
def powi(x,k):
 assert x[0]>=0
 return x[0]**k,x[1]**k
@lru_cache(None)
def c(L):
 if L<=a:return (F(1),F(1))
 lo,hi,_=grid['denom'](L,[(a,L)],512)
 return enc(1/hi,1/lo)
def centered_cov(lo,hi,i,j):
 return ((hi/eta)**(i+j)-(lo/eta)**(i+j))/(i+j)
def mu(lo,hi):
 assert lo>0
 return enc(*grid['logb'](hi/lo))
def invert(A):return [[F(v) for v in rr] for rr in sp.Matrix(A).inv().tolist()]
v=[F(1),F(0),-F('.04')]
def quad(inv,v):return sum(v[i]*inv[i][j]*v[j] for i in range(len(v)) for j in range(len(v)))
# continuum split lower bound: for each subband [s0,s1], use c(C-s0) lower
def split_matrix(k,lower=True):
 out=[[F(0) for j in range(3)] for i in range(3)]
 out[0][0]=c(C)[0 if lower else 1]
 for j in range(k):
  lo,hi=a*j/k,a*(j+1)/k
  cc=c(C-(lo if lower else hi))[0 if lower else 1]
  for i in range(1,3):
   for l in range(1,3):out[i][l]+=cc*centered_cov(lo,hi,i,l)
 return out
lo=1/quad(invert(split_matrix(64,True)),v)
hi=1/quad(invert(split_matrix(64,False)),v)
print('continuum split cap rigorous enclosure',float(lo),float(hi),flush=True)

def run(k,degree):
 # Equal tiny bands, first starts at zero and is not a counting bin.
 edges=[a*j/k for j in range(k+1)]
 means=[None]+[mu(edges[j],edges[j+1]) for j in range(1,k)]
 # All monomials: exponent lower sum >=a; upper sum<C. Each mark distinct.
 marks=[]
 for order in range(2,degree+1):
  for idx in combinations_with_replacement(range(1,k),order):
   if sum(edges[j] for j in idx)<a:continue
   u=sum(edges[j+1] for j in idx)
   if u>=C:continue
   e=tuple(Counter(idx).get(j,0) for j in range(k))
   marks.append((e,C-u))
 def em(e):
  out=(F(1),F(1))
  for j,z in enumerate(e):
   if z:out=mul(out,scale(powi(means[j],z),F(1,factorial(z))))
  return out
 def ep(e,f):
  out=(F(1),F(1))
  for j,(z,w) in enumerate(zip(e,f)):
   if z+w==0:continue
   val=(F(0),F(0))
   for r in range(min(z,w)+1):
    val=plus(val,scale(powi(means[j],z+w-r),F(1,factorial(r)*factorial(z-r)*factorial(w-r))))
   out=mul(out,val)
  return out
 n=3+len(marks)
 G=[[(F(0),F(0)) for j in range(n)] for i in range(n)]
 G[0][0]=c(C)
 for i in range(1,3):
  for j in range(1,3):
   G[i][j]=enc(*tuple(sum(c(C-edges[l+1])[side]*centered_cov(edges[l],edges[l+1],i,j) for l in range(k)) for side in range(2)))
 for f,(e,L) in enumerate(marks):
  u=em(e)
  G[0][3+f]=G[3+f][0]=enc(*mul(c(C),u))
  for i in range(1,3):
   # centered weighted mark covariance; avoid division of interval by using reduced monomial
   tmp=(F(0),F(0))
   for j,z in enumerate(e):
    if not z:continue
    e1=list(e);e1[j]-=1
    moment=((edges[j+1]/eta)**i-(edges[j]/eta)**i)/i
    # E[(U-u)F_e]=moment*E F_(e-e_j) (factorial derivative)
    tmp=plus(tmp,scale(mul(c(max(C-edges[j+1],L)),em(e1)),moment))
   G[i][3+f]=G[3+f][i]=enc(*tmp)
  for ff in range(f+1):
   ee,LL=marks[ff]
   G[3+f][3+ff]=G[3+ff][3+f]=enc(*mul(c(max(L,LL)),ep(e,ee)))
 # midpoint is for numerical proposal only; exact upper norm calculated from all intervals
 H=np.array([[float((l+h)/2) for l,h in row] for row in G])
 target=np.r_[np.array(list(map(float,v))),np.zeros(len(marks))]
 # scale by diagonal to avoid numerical ill-conditioning
 diag=np.sqrt(np.diag(H))
 Hs=H/diag[:,None]/diag[None,:]
 try:
  q=np.linalg.solve(Hs,target/diag)/diag
 except np.linalg.LinAlgError:
  q=np.linalg.lstsq(Hs,target/diag,rcond=1e-12)[0]/diag
 q/=q@target
 # q dot target =1 to numerical precision; exact denominator below
 Q=[F(round(float(z)*10**10),10**10) for z in q]
 num=sum(max(x[0]*Q[i]*Q[j],x[1]*Q[i]*Q[j]) for i,row in enumerate(G) for j,x in enumerate(row))
 base=sum(Q[i]*v[i] for i in range(3))
 cap=num/(base*base)
 print('bands',k,'degree',degree,'forbidden monomials',len(marks),'cap upper',float(cap),'relative gain vs continuum lower',float(1-cap/lo),flush=True)
 if k==4 and degree==2:assert cap<lo
 return cap

if __name__=='__main__':
 pairs=[(4,4),(4,5),(8,4),(8,5)] if '--deep' in sys.argv else [(2,2),(4,2),(4,3),(8,2),(8,3)]
 for k,degree in pairs:
  run(k,degree)
