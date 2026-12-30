"""Rational lower matrices for continuous split cones.
By the new moving-boundary identity these suffice at all atom jumps.
No claim for arbitrary thresholds unless all jump checks are certified.
"""
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter
from pathlib import Path
from math import prod
import runpy,sys,json,os
import numpy as np
root=Path(__file__).resolve().parent
s=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-expanded-cones.py'))
b0=s['b0'];src=s['src'];d=s['d'];L=s['L'];h=s['src']['h'];a=s['a'];b=s['b'];nbw=s['nbw'];grid=src['grid'];step=src['step']
@lru_cache(None)
def refined_low(ids):
 out={0:F(1)};den=1
 for j,n in ids:
  den*=prod(range(1,n+1))
  for _ in range(n):
   tmp=Counter()
   for k,w in out.items():
    for i in range(8):
     m=grid['logb']((L[j]+(i+1)*step)/(L[j]+i*step))[0]
     tmp[k+(j+1)*8+i]+=w*F(grid['floor'](m*10**18),10**18)
   out=tmp
 return [(k*step,w/den) for k,w in out.items()]
@lru_cache(None)
def clower(level,A,dc,mode):
 if level<=0:return F(1)
 I=grid['intervals'](level,d,dc,A)
 Z=prod((u/l for l,u in I),start=F(1))
 if mode=='grid' and I:
  Z=min(Z,grid['denom'](level,I,32)[1])
 return F(grid['floor'](10**14/Z),10**14)
@lru_cache(None)
def lowerlocal(t,t1,yy,dc,mode,nb=4):
 A=yy-t if yy is not None else None
 if A is not None and A<=0:return (F(0),)*6
 a0=min(d,dc*d,A) if A is not None else min(d,dc*d)
 C=(h-t1)/2-d/1000
 if C<=a0:return None
 B=a0/d;R=[[F(0)]*3 for i in range(3)];R[0][0]=clower(C,A,dc,mode)
 for i in range(1,3):
  for j in range(1,3):
   R[i][j]=sum(clower(C-a0*F(k,nb),A,dc,mode)*(F(k+1,nb)**(i+j)-F(k,nb)**(i+j))/(i+j) for k in range(nb))
 return src['to_raw'](R[0][0],R,B)
def lo_groups(pts,mode='euler',alljumps=True):
 # Full group family relative to fixed coarse factorial boxes and 5 prefixes,
 # with same strict per-subbox budget as split-margin.py.
 th=sorted(set(r/d for g,n,w,r,z in pts if 0<r/d<=1)|{F(1)}) if alljumps else src['thresholds']
 print('thresholds',len(th),flush=True)
 tuples=[lab[1] for lab,lo,hi in b0['eq'] if lab[0]=='T']+[()]
 out=[]
 for ids in tuples:
  cells=refined_low(ids);od=sum(v for j,v in ids)
  for end in [None,*range(nbw)]:
   yy=None if end is None else a+(b-a)*(end+1)/nbw
   for dc in th:
    rr=[F(0)]*6;good=True
    for t,mu in cells:
     # For any dc in (0,1], require C>a(dc), or handle domains
     # up to a limiting equality. If a positive contributing cell is
     # ineligible here the comparison is not asserted.
     hh=lowerlocal(t,t+od*step,yy,dc,mode)
     if hh is None:good=False;break
     for j in range(6):rr[j]+=mu*hh[j]
    if not good or rr[0]<=0:continue
    ref=min(F(1),dc,(yy-min(t for t,mu in cells))/d) if yy is not None else dc
    if ref<=0:continue
    out.append((ids,end,dc,tuple(rr),ref))
 return out
def audit():
 data=json.load(open(root/'gold-expanded-cones-split-mid.json'));pts=[b0['point'](x[:5]) for x in data['points']];ws=np.array([float(F(x[-1])) for x in data['points']])
 mode=sys.argv[1] if len(sys.argv)>1 else 'euler';spec=lo_groups(pts,mode)
 E,A,aux=b0['matrices'](pts,b0['readcuts']());gs=s['mdat'](spec,aux)
 eig,n,c=s['directions'](ws,gs,0.0)
 print(mode,'lower groups',len(spec),'nonzero',len(gs),'worst',eig,'violations',n,flush=True)
if __name__=='__main__':audit()

def directional_test():
 # Reuse J=3 old common-budget counterexample vector, now raw coordinates.
 # C=.06, eta=.04, A=.025, thresholds .50 and .55. At both, the
 # forbidden interval is contiguous (a,C]. Use exact interval arithmetic.
 eta=F('.04');C=F('.06');p=[F(1),-F(8,5),F(16),-F(32)]
 def qnorm(delta,nb=64):
  a0=eta*delta;v=a0/eta;mean=p[0]+sum(p[i]*v**i/i for i in range(1,4))
  def cb(L):
   if L<=a0:return F(1),F(1)
   lo,hi,_=grid['denom'](L,[(a0,L)],128)
   return 1/hi,1/lo
  cc=cb(C);lo=cc[0]*mean*mean;hi=cc[1]*mean*mean
  for k in range(nb):
   l=a0*k/nb;u=a0*(k+1)/nb
   I=sum(p[i]*p[j]*((u/eta)**(i+j)-(l/eta)**(i+j))/(i+j) for i in range(1,4) for j in range(1,4))
   assert I>=0
   lo+=I*cb(C-l)[0];hi+=I*cb(C-u)[1]
  return lo,hi
 x=qnorm(F(1,2));y=qnorm(F(11,20))
 print('J3 shared-budget negative derivative direction, split quadratics',tuple(map(float,x)),tuple(map(float,y)), 'strict gain lower',float(y[0]-x[1]),flush=True)
 assert y[0]>x[1]
