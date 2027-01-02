"""Independent exact verification of the restricted BASE support split dual.
Reconstruct each arithmetic outer-cap integral from its refined boxes.
No LP, no floating eigenvalues, no trust in the stored right-hand sides.
"""
from pathlib import Path
from fractions import Fraction as F
from math import comb,prod
import json,sys,ast,runpy
root=Path(__file__).resolve().parent
path=root/'chatgpt-2026-12-30-wall-II-split-continuous-dual.json'
d0=json.load(open(path))
assert d0['mode']=='grid'
sys.argv=[sys.argv[0],'grid']
src=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-split-margin.py'))
base=src['src'];eq=base['eq'];seed=base['seed'];poly=base['polys'];zmax=base['zmax'];minimum=base['minimum']
d=src['d'];a=src['a'];b=src['b'];step=src['step'];nbw=src['nbw']
yy={}
targets={lab:(lo,hi) for lab,lo,hi in eq}
for lab,v,lo,hi in d0['eq']:
 lab=ast.literal_eval(lab);assert lab not in yy and targets[lab]==(F(lo),F(hi))
 yy[lab]=F(v)
Y=[(j,yy[lab]) for j,(lab,lo,hi) in enumerate(eq) if lab in yy]
cuts=[]
for ids,end,dc,p,sc,cap,z in d0['cuts']:
 ids=tuple(tuple(x) for x in ids);dc=F(dc);p=tuple(F(v) for v in p);sc=F(sc);cap=F(cap);z=F(z)
 assert z>=0 and sc>0 and 0<dc<=1 and len(p)==3
 assert end is None or end in range(nbw)
 assert not ids or ('T',ids) in targets
 y=None if end is None else a+(b-a)*(end+1)/nbw
 od=sum(v for j,v in ids);rr=[F(0)]*6
 for t,mu in src['refined'](ids):
  h=src['local'](t,t+od*step,y,dc,'split')
  assert h is not None
  for j in range(6):rr[j]+=mu*h[j]
 x,y,z0,u,w,f=rr
 q=(x*p[0]**2+2*y*p[0]*p[1]+2*z0*p[0]*p[2]+u*p[1]**2+2*w*p[1]*p[2]+f*p[2]**2)/sc
 assert cap==q
 cuts.append((ids,end,dc,p,sc,cap,z))
bound=sum(v*(hi if v>=0 else lo) for j,v in Y for lab,lo,hi in [eq[j]])+sum(z*cap for ids,end,dc,p,sc,cap,z in cuts)
assert bound==F(d0['bound']) and bound<-F(5589,10**7)
mins=[]
for i,(gg,n,ww,rr) in enumerate(seed):
 co=[sum(y*poly[i][j][k] for j,y in Y) for k in range(3)]
 for ids,end,dc,p,sc,cap,z in cuts:
  if (end is not None and gg>end) or rr/d>dc:continue
  T=F(prod(comb(n[j],v) if n[j]>=v else 0 for j,v in ids))/sc
  lin=p[0]+p[1]*rr/d
  co[0]+=z*T*lin*lin;co[1]+=z*2*T*lin*p[2];co[2]+=z*T*p[2]*p[2]
 m,loc=minimum(*co,zmax[i]);assert m>=0,(i,str(m))
 mins.append(m)
print('VERIFIED split outer dual, base points',len(seed),'exact equalities',len(Y),'nonnegative cone cuts',len(cuts),'min column',float(min(mins)),'target upper',float(bound))
