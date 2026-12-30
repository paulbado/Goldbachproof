"""Joint conditional slack moments via a support-function separation.
Every generated row is exact for every admissible integer count/log column.
A fixed finite witness rejection must still be distinguished from global exclusion.
"""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from collections import Counter
from itertools import combinations
import runpy,sys,json,numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,hstack,vstack
root=Path(__file__).resolve().parent
j=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-continuum-joint.py'));b0=j['b0'];eq=j['eq'];L=j['L'];U=j['U'];h=j['h'];d=j['d']
D=[u-l for l,u in zip(L,U)]
@lru_cache(None)
def targets():
 out=[]
 for lab,lo,hi in [(('T',()),F(1),F(1))]+[row for row in eq if row[0][0]=='T']:
  ids=lab[1];cc=dict(ids);t1=sum(U[k]*v for k,v in ids)
  for k in range(len(L)):
   if t1+U[k]>=h:continue
   l,u=j['logb'](U[k]/L[k]);c=cc.get(k,0)
   lo0=lo*(1+c/u)*(D[k]-L[k]*u);hi0=hi*(1+c/l)*(D[k]-L[k]*l)
   assert 0<lo0<=hi0
   out.append((ids,k,lo0,hi0))
 return out
def slack(p):g,n,w,r,z=p;return w-r-sum(nn*l for nn,l in zip(n,L))
def greedy(Q,n,S):
 out=F(0)
 for k in sorted(range(len(Q)),key=lambda k:-Q[k]):
  u=min(S,n[k]*D[k]);S-=u;out+=u*Q[k]
 assert S==0
 return out
def proofrow(beta,pts):
 """Exact column support and RHS lower bound; beta is any rational vector."""
 tar=targets();lo=sum(b*(l if b>=0 else u) for b,(ids,k,l,u) in zip(beta,tar));cache={}
 for p in pts:
  n=p[1]
  if n not in cache:
   Q=[F(0)]*len(D)
   for b,(ids,k,l,u) in zip(beta,tar):
    if b:Q[k]+=b*b0['tupleT'](n,ids)
   cache[n]=Q
 return lo,[greedy(cache[p[1]],p[1],slack(p)) for p in pts]
def nrow(beta,pts,aux):
 N,G,W,R,Z,V,T,mask=aux;q=np.zeros((len(pts),len(D)))
 for b,(ids,k,l,u) in zip(beta,targets()):
  if b:q[:,k]+=float(b)*T(ids)
 idx=np.argsort(-q,axis=1);aa=np.arange(len(pts))
 A=np.maximum(0,W-R-N@np.array(L,float));coef=np.zeros(len(pts))
 for i in range(len(D)):
  k=idx[:,i];cap=np.array(D,float)[k]*N[aa,k];x=np.minimum(A,cap);A-=x;coef+=q[aa,k]*x
 lo=sum(b*(l if b>=0 else u) for b,(ids,k,l,u) in zip(beta,targets()))
 return lo,coef
def separate(pts,weights,verbose=True):
 """Mass fixed. LP finds closest common conditional moment vector."""
 p0=[(p,float(w)) for p,w in zip(pts,weights) if w>1e-12]
 pts=[p for p,w in p0];W=[w for p,w in p0];m=len(pts);tar=targets();nt=len(tar)
 # y_(i,j) is atom i allocation; moment matrix includes its weight.
 ixs=[(i,k) for i,p in enumerate(pts) for k in range(len(D)) if p[1][k]>0 and slack(p)>0]
 n=len(ixs);irow=np.array([i for i,k in ixs],dtype=int);kk=np.array([k for i,k in ixs],dtype=int)
 E=csr_matrix((np.ones(n),(irow,np.arange(n))),shape=(m,n))
 # Exact target scaling; numerical solver proposal only.
 mid=np.array([float((lo+hi)/2) for ids,k,lo,hi in tar])
 vals=[];rr=[];cc=[]
 Tcache={}
 for row,(ids,k,lo,hi) in enumerate(tar):
  if ids not in Tcache:Tcache[ids]=np.array([b0['tupleT'](p[1],ids) for p in pts])
  sel=np.flatnonzero(kk==k);v=Tcache[ids][irow[sel]]*np.array(W)[irow[sel]]/mid[row];nz=v!=0
  vals.extend(v[nz]);rr.extend([row]*int(sum(nz)));cc.extend(sel[nz])
 M=csr_matrix((vals,(rr,cc)),shape=(nt,n))
 A=vstack([hstack([M,csr_matrix(-np.ones((nt,1)))]),hstack([-M,csr_matrix(-np.ones((nt,1)))])],format='csr')
 bounds=[(0,float(pts[i][1][k]*D[k])) for i,k in ixs]+[(0,None)]
 sol=linprog(np.r_[np.zeros(n),1.],A_eq=hstack([E,csr_matrix((m,1))]),b_eq=[float(slack(p)) for p,w in p0],A_ub=A,b_ub=np.r_[np.ones(nt),-np.ones(nt)],bounds=bounds,method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
 if not sol.success:
  if verbose:print('shared moment LP error',sol.message,flush=True)
  return None
 if verbose:print('shared moment LP',m,'points',n,'assignment vars',nt,'moment rows','min relative error',sol.x[-1],flush=True)
 if sol.x[-1]<1e-8:return None
 mult=sol.ineqlin.marginals
 beta0=(mult[:nt]-mult[nt:])/mid
 beta=[F(round(float(b)*10**9),10**9) for b in beta0]
 # Numerical score checked exactly for given witness in standalone audit.
 return beta
def audit(path):
 D0=json.load(open(path));pts=[b0['old'][p[0]] if len(p)==2 else b0['point'](p[:5]) for p in D0['points']];weights=[F(p[-1]) for p in D0['points']]
 beta=separate(pts,weights)
 if beta is None:return
 lo,coef=proofrow(beta,pts)
 raw=sum(w*x for w,x in zip(weights,coef))
 # Correction bounds proven in previous exact verifiers.
 base=Path(path).name;q={'chatgpt-2026-12-30-wall-II-harmonic-transport-witness.json':F('0.00002208'),'chatgpt-2026-12-30-wall-II-continuum-joint-witness.json':F(7,10**9)}.get(base,F(D0.get('correction_bound','0')))
 error=sum(q*weights[k]*abs(coef[k]) for k in D0.get('basis',[]))
 print('target lower',float(lo),'support upper',float(raw+error),'gap',float(lo-raw-error),'beta nonzero',sum(b!=0 for b in beta),flush=True)
 if q:assert lo-raw-error>0
 json.dump({'beta':[str(b) for b in beta],'target':str(lo),'raw':str(raw),'error':str(error)},open(root/(base.replace('.json','')+'-shared-flow-cut.json'),'w'))
def audit_simple(path):
 D0=json.load(open(path));pts=[b0['point'](p[:5]) for p in D0['points']];weights=[F(p[-1]) for p in D0['points']]
 pairs={(((0,1),),4):F(1),(((1,1),),4):F(3,2),(((4,1),),0):F(1),(((4,1),),1):F(1),(((0,1),(1,1)),2):F(5,4),(((0,1),(2,1)),1):F(1,2),(((1,1),(2,1)),0):F(1,2)}
 beta=[pairs.get((ids,k),F(0)) for ids,k,lo,hi in targets()]
 lo,co=proofrow(beta,pts);q=F(D0['correction_bound']);error=sum(q*weights[k]*abs(co[k]) for k in D0['basis']);raw=sum(x*y for x,y in zip(co,weights));print('simple coefficient target',float(lo),'capacity',float(raw+error),'gap',float(lo-raw-error),flush=True);assert lo-raw-error>F('.00430249660')
if __name__=='__main__':
 for path in sys.argv[1:]:
  if path=='--simple':continue
  if '--simple' in sys.argv:audit_simple(path)
  else:audit(path)
