"""Verify simultaneous finite support static constraints exactly (rational interval correction).
No exact certificate of full continuum or arithmetic realizability is implied.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
import runpy,json,sys,numpy as np
from scipy.linalg import qr
root=Path(__file__).resolve().parent
rt=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-residual-tuple-transport.py'));j=rt['j'];b0=j['b0'];eq=j['eq'];L=j['L'];U=j['U'];h=j['h'];d=j['d']
def verify(path):
 D=json.load(open(path));pts=[b0['point'](p[:5]) for p in D['points']];W=[F(p[-1]) for p in D['points']];nd=len(eq)
 assert min(W)>0 and all(b0['valid'](p) for p in pts)
 E=[b0['ecol'](p) for p in pts]
 M=np.array(E,dtype=float).T;M=M/np.maximum(np.linalg.norm(M,axis=1),1e-30)[:,None]
 _,rr,piv=qr(M*np.sqrt(np.array(W,dtype=float))[None,:],pivoting=True,mode='economic')
 basis=list(map(int,piv[:nd]));assert len(basis)==nd
 diff=[(lo+hi)/2-sum(w*e[i] for w,e in zip(W,E)) for i,(_,lo,hi) in enumerate(eq)]
 rad=[(hi-lo)/2 for _,lo,hi in eq]
 B=np.array([E[j] for j in basis],dtype=float).T;M=np.linalg.inv(B)
 MM=[[F(round(float(v)*10**14),10**14) for v in row] for row in M]
 sparse=[[(i,v) for i,v in enumerate(E[j]) if v] for j in basis]
 rho=F(0);beta=F(0)
 for i,jj in enumerate(basis):
  row=MM[i]
  rho=max(rho,sum(abs(F(i==k)-sum(row[t]*v for t,v in col))*W[l] for k,(l,col) in enumerate(zip(basis,sparse)))/W[jj])
  beta=max(beta,(abs(sum(v*r for v,r in zip(row,diff)))+sum(abs(v)*r for v,r in zip(row,rad)))/W[jj])
 assert rho<1 and beta<1-rho
 q=beta/(1-rho);Bs=set(basis);errs=[w*q if i in Bs else F(0) for i,w in enumerate(W)]
 print('correction',float(rho),float(beta),float(q),'minimum positive weight',float(min(W)*(1-q)),flush=True)
 stats={}
 def check(typ,cv,co):
  upper=sum(w*x+er*abs(x) for w,x,er in co)
  gap=cv-upper
  assert gap>=0,(typ,float(gap))
  n,mi=stats.get(typ,(0,None));stats[typ]=(n+1,gap if mi is None else min(mi,gap))
 for lab,cv in j['rows']():
  check(lab[0],cv,[(w,x,er) for p,w,er in zip(pts,W,errs) for x in [j['coef'](lab,p)] if x])
 cuts=b0['readcuts']();ul=[b0['ucol'](p,cuts) for p in pts]
 for k,cut in enumerate(cuts):check('old PSD directions',cut[-1],[(w,row[k],er) for w,row,er in zip(W,ul,errs) if row[k]])
 cache={}
 def pre(ids):
  if ids not in cache:
   cc=dict(ids);t0=sum(L[k]*v for k,v in ids);out=[]
   for (g,n,w,r,z),ww,er in zip(pts,W,errs):
    T=b0['tupleT'](n,ids)
    if T and g<5:
     x=(r+sum((n[k]-cc.get(k,0))*L[k] for k in range(len(L))))/d
     t=max(t0,w-r-sum((n[k]-cc.get(k,0))*U[k] for k in range(len(L))))
     out.append((g,T*ww,T*er,x,t))
   cache[ids]=out
  return cache[ids]
 for ids,gl,gh,slope,cv in rt['residual_cuts']():
  check('residual',cv,[(w,x-slope,er) for g,w,er,x,t in pre(ids) if gl<=g<=gh])
 for ids,gl,gh,b,cv,cv2 in rt['tuple_cuts']():
  check('tuple positive',cv,[(w,max(F(0),(t-b)/d),er) for g,w,er,x,t in pre(ids) if gl<=g<=gh])
  check('tuple tail',cv2,[(w,F(t>b),er) for g,w,er,x,t in pre(ids) if gl<=g<=gh])
 for lab,lo,hi in [(('T',()),F(1),F(1))]+[row for row in eq if row[0][0]=='T']:
  ids=lab[1];cc=dict(ids);t1=sum(U[k]*v for k,v in ids);eligible=[k for k in range(len(L)) if t1+U[k]<h]
  pre0=[]
  for (g,n,w,r,z),ww,er in zip(pts,W,errs):
   T=b0['tupleT'](n,ids)
   if T:pre0.append((T*ww,T*er,n,w-r-sum(nn*l for nn,l in zip(n,L))))
  want={}
  for k in eligible:
   lam=j['logb'](U[k]/L[k])[1];want[k]=lo*(1+cc.get(k,0)/lam)*(U[k]-L[k]-L[k]*lam)
  for l in range(1,len(eligible)+1):
   for sub in combinations(eligible,l):
    dem=sum(want[k] for k in sub)
    check('bin slack',-dem,[(ww,-min(A,sum(n[k]*(U[k]-L[k]) for k in sub)),er) for ww,er,n,A in pre0])
 print('verified all static',[(k,n,float(v)) for k,(n,v) in stats.items()],flush=True)
 data={'points':D['points'],'basis':basis,'correction_bound':str(q),'source_raw':Path(path).name}
 name=root/'chatgpt-2026-12-30-wall-II-shared-flow-intermediate-witness.json';json.dump(data,open(name,'w'))
 return name
if __name__=='__main__':verify(sys.argv[1])
