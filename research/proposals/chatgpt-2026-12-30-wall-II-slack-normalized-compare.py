"""Certify strict improvement of minimax relative shared moment deficit.
Floating LP is optional for candidate generation; exact audit uses saved x.
"""
from pathlib import Path
from fractions import Fraction as F
import runpy,json,sys,os,numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,hstack,vstack
root=Path(__file__).resolve().parent
m=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-mixed-slack-flow.py'))
f=m['f'];b0=m['b0'];D=m['D'];slack=m['slack']
wpath=Path(os.environ.get('WITNESS',str(root/'chatgpt-2026-12-30-wall-II-all-cuts-static-witness.json')))
A=json.load(open(wpath));pts=[b0['point'](p[:5]) for p in A['points']];W=[F(p[-1]) for p in A['points']];q=F(A['correction_bound']);err=[q*w if i in A['basis'] else F(0) for i,w in enumerate(W)]
mode=os.environ.get('MODE','old');oldrows=m['target_rows'](mode);mixedrows=m['target_rows']('mix');outpath=root/('chatgpt-2026-12-30-wall-II-'+(wpath.stem.split('wall-II-')[-1]+'-'+mode if 'WITNESS' in os.environ else 'old')+'-slack-primal.json')
def generate():
 pairs=[(i,k) for i,p in enumerate(pts) if slack(p)>0 for k,v in enumerate(p[1]) if v>0];n=len(pairs);np0=len(pts);ii=np.array([i for i,k in pairs]);ks=np.array([k for i,k in pairs]);ee=csr_matrix((np.ones(n),(ii,np.arange(n))),shape=(np0,n));M=[]
 for key,l,u in oldrows:
  vec=np.zeros(n);inds=np.flatnonzero(ks==key[1]);vec[inds]=[float(m['rowfactor'](pts[ii[t]],key)*W[ii[t]]/((l+u)/2)) for t in inds];M.append(csr_matrix(vec.reshape(1,-1)))
 M=vstack(M,format='csr');rr=vstack([hstack([M,csr_matrix(-np.ones((len(oldrows),1)))]),hstack([-M,csr_matrix(-np.ones((len(oldrows),1)))] )],format='csr')
 sol=linprog(np.r_[np.zeros(n),1.],A_eq=hstack([ee,csr_matrix((np0,1))]),b_eq=np.array([float(slack(p)) for p in pts]),A_ub=rr,b_ub=np.r_[np.ones(len(oldrows)),-np.ones(len(oldrows))],bounds=[(0,float(D[k]*pts[i][1][k])) for i,k in pairs]+[(0,None)],method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9});assert sol.success
 print('old approx residual',sol.x[-1]);X=[[F(0)]*len(D) for p in pts]
 for (i,k),val in zip(pairs,sol.x[:-1]):X[i][k]=min(D[k]*pts[i][1][k],max(F(0),F(round(float(val)*10**12),10**12)))
 for i,p in enumerate(pts):
  v=slack(p)-sum(X[i]);
  for k in range(len(D)):
   if v>0:t=min(v,D[k]*p[1][k]-X[i][k]);X[i][k]+=t;v-=t
   if v<0:t=min(-v,X[i][k]);X[i][k]-=t;v+=t
  assert v==0
 json.dump({'x':[[str(v) for v in x] for x in X]},open(outpath,'w'))
def verify():
 X=[[F(v) for v in p] for p in json.load(open(outpath))['x']];assert len(X)==len(pts)
 for row,p in zip(X,pts):
  assert len(row)==len(D) and sum(row)==slack(p)
  assert all(0<=v<=dj*nj for v,dj,nj in zip(row,D,p[1]))
 gaps=[]
 for key,lo,hi in oldrows:
  c=[m['rowfactor'](p,key)*x[key[1]] for p,x in zip(pts,X)]
  l=sum((w-e)*v for w,e,v in zip(W,err,c));u=sum((w+e)*v for w,e,v in zip(W,err,c));g=max(1-l/hi,u/lo-1)
  gaps.append((g,key))
 best=max(gaps);print('old verified max relative error <',float(best[0]),'attaining',best[1]);
 if 'WITNESS' in os.environ:
  import ast
  targetmode=os.environ.get('TARGETMODE','oldmixsel');R=json.load(open(wpath.stem+'-'+targetmode+'-cut.json'));lookup={ast.literal_eval(k):F(b) for k,b,_,_ in R['terms']}
  rows=m['target_rows'](targetmode)+[(k,F(0),u) for k,u in m['selected_rows'](targetmode)];beta=[lookup.get(k,F(0)) for k,_,_ in rows];assert sum(v!=0 for v in beta)==len(lookup)
  target,co=m['exact'](rows,beta,pts);sup=sum(w*v+e*abs(v) for w,e,v in zip(W,err,co));den=sum(abs(b)*hi for b,(key,lo,hi) in zip(beta,rows));g=(target-sup)/den;print('mixed/selected certified min error >',float(g),'normalized gain >',float(g-best[0]));assert g-best[0]>0;return
 assert best[0]<F('.296411')
 # Explicit numerical dual rounded to nine decimal places, then independent rational support check.
 lookup={(((0,1),),4,'1'):F('49.440095601'),(((1,1),),4,'1'):F('133.103634264'),(((4,1),),0,'1'):F('48.253727155'),(((4,1),),1,'1'):F('73.017491946'),(((0,1),(1,1)),2,'1'):F('91.271864932'),(((0,1),(2,1)),1,'1'):F('36.508745973'),(((1,1),(2,1)),0,'1'):F('51.917959122'),(((4,1),),0,'Z'):F('8.436294518')}
 rows=oldrows+mixedrows;beta=[lookup.get(key,F(0)) for key,_,_ in rows];assert sum(v!=0 for v in beta)==8
 target,co=m['exact'](rows,beta,pts);sup=sum((w+e)*v for w,e,v in zip(W,err,co));den=sum(b*hi for b,(key,lo,hi) in zip(beta,rows));g=(target-sup)/den
 print('mixed target lower',float(target),'support upper',float(sup),'normalization upper',float(den),'certified min relative error >',float(g))
 assert g>F('.2965974');assert g-best[0]>F('.0001864')
 print('strict gain >.0001864 in relative minimax deficit')
if __name__=='__main__':
 if '--generate' in sys.argv:generate()
 verify()
