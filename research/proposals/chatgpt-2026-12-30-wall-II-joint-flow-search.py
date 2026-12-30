"""Numerical all-rows shared-flow and PSD cutting-plane solve.
This is an explicitly finite candidate search, never a continuum certificate.
"""
from pathlib import Path
from fractions import Fraction as F
import runpy,numpy as np,json,os
from scipy.sparse import csr_matrix,vstack
root=Path(__file__).resolve().parent
a=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-all-cuts-search.py'))
f=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-shared-bin-flow.py'))
j=a['j'];b0=j['b0'];s=j['s'];e=j['e'];eq=j['eq'];d=j['d']
def run():
 names=['gold-continuum-euler-mid','gold-expanded-cones-both-mid','gold-harmonic-transport-mid','gold-continuum-joint-mid','gold-all-cuts-static-mid-rowgen']
 p0=b0['makepts'](int(os.environ.get('SAMPLE','200')));rng=np.random.default_rng(202612302210);nmax=int(os.environ.get('NMAX','8500'))
 prev=[b0['point'](p[:5]) for fp in names if (root/(fp+'.json')).exists() for p in json.load(open(root/(fp+'.json')))['points']]
 if len(p0)>nmax:p0=[p0[i] for i in sorted(rng.choice(len(p0),nmax,replace=False))]
 pts=list(dict.fromkeys(prev+b0['old']+p0));pts=[p for p in pts if b0['valid'](p) and p[3]>=d/80]
 E,A,allcuts,aux=a['static'](pts);ix={p:k for k,p in enumerate(pts)};w=np.zeros(len(pts))
 for p in json.load(open(root/'gold-all-cuts-static-mid-rowgen.json'))['points']:w[ix[b0['point'](p[:5])]]=float(F(p[-1]))
 cv=np.array([float(c[-1]) for c in allcuts]);scale=np.where(abs(cv)<1e-14,0.,np.maximum(abs(cv),1e-6))
 slack=(cv-A@w)/np.maximum(scale,1e-6)
 active=list(sorted(set(range(len(b0['readcuts']())+len(j['rows']())))|set(np.where(slack<.12)[0])))
 acuts=[allcuts[i] for i in active];Ac=A[active];seen=set(acuts);aset=set(active)
 allth=set();gsproj=None;gs=None
 for it in range(100):
  # Verify and add full static rows; new shared-flow cut optimizes over all atoms.
  beta=f['separate'](pts,w)
  if beta is not None:
   lo,coef=f['nrow'](beta,pts,aux);gap=float(lo)-coef@w
   print('flow gap',gap,'nonzero',sum(b!=0 for b in beta),flush=True)
   if gap>1e-7:
    sf=max(abs(lo),F(1,10**12));c=(('shared',it,tuple(beta)),-lo/sf)
    acuts.append(c);Ac=vstack([Ac,csr_matrix((-coef/float(sf)).reshape(1,-1))],format='csr')
  # Add PSD when static and flow close, or in parallel once flow partially compatible.
  if (beta is None or gap<.01) and not os.environ.get('FLOW_ONLY'):
   if gsproj is None:gsproj=s['mdat'](s['groups']('proj'),aux)
   th=set(p[3]/d for p in [pts[i] for i in np.where(w>1e-10)[0]]+b0['old'] if 0<p[3]/d<=1)|{F(1)}
   if not th<=allth:
    allth|=th;spec=e['lo_groups']([(0,(),F(0),dc*d,F(0)) for dc in allth],'euler');gs=s['mdat'](spec,aux)+gsproj
   worst,cnt,new=s['directions'](w,gs,.00002)
   new=[(v,c,k) for v,c,k in sorted(new,key=lambda x:x[0])[:150] if k not in seen]
   seen.update(k for v,c,k in new);acuts.extend(k for v,c,k in new)
   if new:Ac=vstack([Ac]+[c for v,c,k in new],format='csr')
   print('PSD',worst,cnt,len(new),flush=True)
  else:worst=-1
  if beta is None and (worst>.000018 or os.environ.get('FLOW_ONLY')) and min(cv-A@w)>=-1e-9:
   nz=np.where(w>1e-12)[0];print('combined candidate',len(nz),flush=True)
   json.dump({'points':[b0['dumppt'](pts[i])+[str(F(round(float(w[i])*10**15),10**15))] for i in nz],'mode':'flow' if os.environ.get('FLOW_ONLY') else 'joint'},open(root/'gold-shared-flow-mid'+os.environ.get('TAG','')+'.json','w'));return
  sol=a['solve'](E,Ac,acuts);print('iter',it,len(acuts),'LP',sol.success,sol.x[-1] if sol.success else sol.message,flush=True)
  if not sol.success or sol.x[-1]<-1e-7:return
  w=sol.x[:-1]
  rem=cv-A@w-scale*sol.x[-1]
  new=[i for i in np.argsort(rem) if rem[i]<-1e-8 and i not in aset][:150]
  print('static excluded worst',float(min(rem)),'new',len(new),flush=True)
  if new:
   aset.update(new);acuts.extend(allcuts[i] for i in new);Ac=vstack([Ac,A[new]],format='csr')
  # Save intermediate valid static profile with flow error for reproducibility.
  if min(cv-A@w)>-1e-9:
   nz=np.where(w>1e-12)[0]
   json.dump({'points':[b0['dumppt'](pts[i])+[str(F(round(float(w[i])*10**15),10**15))] for i in nz],'margin':float(sol.x[-1])},open(root/'gold-shared-flow-intermediate.json','w'))
if __name__=='__main__':run()
