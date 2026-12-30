"""Numerical search for coarse pattern compatibility with refined marked
transport rows. This is not an exact feasibility/global exclusion proof."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
import runpy,json,sys,numpy as np
from scipy.sparse import csr_matrix,vstack,diags
root=Path(__file__).resolve().parent
j=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-continuum-joint.py'))
b0=j['b0'];eq=j['eq'];d=j['d'];h=j['h'];L=j['L'];wb=j['wb']
def caps():
 for lab,lo,hi in eq:
  if lab[0]!='T':continue
  ids=lab[1];t0=sum(L[i]*v for i,v in ids);on=j['refined'](ids)
  for gl in range(5):
   for gh in range(gl,5):
    y=wb(gh)[1];wl=wb(gl)[0]
    if y<=t0:continue
    for f in (F(0),F(1,4),F(1,2),F(3,4),F(7,8)):
     slope=f*(y-t0)/d
     cap=F(0)
     for tt,wt in on:
      ll=max(wl,tt,tt+d*slope)
      if ll>=y:continue
      coef=h-tt-d*slope
      assert coef>0
      cap+=wt*(2/d)*(coef*j['logb']((h-ll)/(h-y))[1]-(y-ll))
     yield (ids,gl,gh,slope),j['up'](cap)
def run():
 prev=json.load(open(root/'gold-continuum-euler-mid.json'))['points']
 p0=b0['makepts'](250);rng=np.random.default_rng(202612301811);nmax=12000
 if len(p0)>nmax:p0=[p0[i] for i in sorted(rng.choice(len(p0),nmax,replace=False))]
 pts=list(dict.fromkeys([b0['point'](p[:5]) for p in prev]+b0['old']+p0))
 pts=[p for p in pts if b0['valid'](p) and p[3]>=d/80]
 cut0=b0['readcuts']();E,A,aux=b0['matrices'](pts,cut0)
 rs=j['rows']();As=j['matrix'](rs,aux)
 N,G,W,R,Z,V,T,mask=aux
 cs=list(caps());S=[];cn=[]
 for (ids,gl,gh,slope),cv in cs:
  m=T(ids)*(G>=gl)*(G<=gh)
  S.append(csr_matrix((m*(R/float(d)-float(slope))).reshape(1,-1)))
  cn.append((('marked',ids,gl,gh,slope),cv))
 CC=rs+cn
 As=vstack([As]+S,format='csr')
 sc=[max(abs(cv),F(1,10**7)) for lab,cv in CC]
 As=diags([1/float(q) for q in sc])@As
 CC=[(lab,cv/q) for (lab,cv),q in zip(CC,sc)]
 A=vstack([A,As],format='csr')
 print('columns',len(pts),'inherited upper rows',len(cut0)+len(rs),'new transport rows',len(cs),'eq',len(eq),flush=True)
 sol=b0['LP'](E,A,cut0+CC)
 print('LP',sol.success,sol.x[-1] if sol.success else sol.message,flush=True)
 if sol.success:
  w=sol.x[:-1];nz=np.where(w>1e-12)[0]
  print('positive support',len(nz),'max eq error',max(abs(E@w-b0['mid'])),'min normed slack',min(np.array([float(v[-1]) for v in cut0+CC])-A@w),flush=True)
  if sol.x[-1]>0:
   json.dump({'points':[b0['dumppt'](pts[i])+[str(F(round(float(w[i])*10**15),10**15))] for i in nz]},open(root/'gold-harmonic-transport-mid.json','w'))
if __name__=='__main__':run()
