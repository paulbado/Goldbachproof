"""Joint numerical outer-cone search for residual, tuple, shared bin slack and PSD.
Never infer continuous infeasibility from a finite candidate grid.
"""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from collections import Counter
import runpy, json, numpy as np, os, time
from scipy.sparse import csr_matrix,vstack,hstack,diags
from scipy.optimize import linprog
root=Path(__file__).resolve().parent
rt=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-residual-tuple-transport.py'))
j=rt['j'];b0=j['b0'];e=j['e'];s=j['s'];L=j['L'];U=j['U'];d=j['d'];h=j['h'];wb=j['wb'];eq=j['eq']
lf=np.array(L,float);uf=np.array(U,float)
def static(pts):
 cut0=b0['readcuts']();E,A,aux=b0['matrices'](pts,cut0)
 rs=j['rows']();As=j['matrix'](rs,aux)
 N,G,W,R,Z,V,T,mask=aux
 n0=N@lf;n1=N@uf;sr=np.maximum(0,W-R-n0)
 out=[];labels=[]
 def add(lab,cv,v):
  out.append(csr_matrix(v.reshape(1,-1)));labels.append((lab,cv))
 for ids,gl,gh,slope,cv in rt['residual_cuts']():
  nres=n0-float(sum(L[k]*v for k,v in ids));m=T(ids)*(G>=gl)*(G<=gh)
  add(('residual',ids,gl,gh,slope),cv,m*((R+nres)/float(d)-float(slope)))
 for ids,gl,gh,a,cv,cv2 in rt['tuple_cuts']():
  cc0=float(sum(L[k]*v for k,v in ids));cc1=float(sum(U[k]*v for k,v in ids))
  tl=np.maximum(cc0,W-R-n1+cc1);m=T(ids)*(G>=gl)*(G<=gh)
  add(('positive',ids,gl,gh,a),cv,m*np.maximum(0,(tl-float(a))/float(d)))
  # Rational grid comparisons at discontinuities: use rational exact when near.
  q=tl-float(a);tail=q>1e-12
  near=np.where((m!=0)&(np.abs(q)<=1e-12))[0]
  for i in near:
   _,n,w,r,z=pts[i];B=max(sum(L[k]*v for k,v in ids),w-r-sum((n[k]-dict(ids).get(k,0))*U[k] for k in range(len(U))))
   tail[i]=B>a
  add(('tail',ids,gl,gh,a),cv2,m*tail)
 for (typ,lo,hi) in [(('T',()),F(1),F(1))]+[row for row in eq if row[0][0]=='T']:
  ids=typ[1];cc=dict(ids);t1=sum(U[k]*v for k,v in ids);elig=[k for k in range(len(L)) if t1+U[k]<h]
  want={}
  for k in elig:
   lam=j['logb'](U[k]/L[k])[1];val=U[k]-L[k]-L[k]*lam
   want[k]=lo*(1+cc.get(k,0)/lam)*val
  for l in range(1,len(elig)+1):
   for sub in combinations(elig,l):
    dem=sum(want[k] for k in sub);capacity=N[:,sub]@(uf[list(sub)]-lf[list(sub)])
    add(('slack',ids,sub),-dem,-T(ids)*np.minimum(sr,capacity))
 # Quantized inherited Htail, strengthened by full residual. Omitted by default
 # to give a smaller feasible first problem; dynamically add in next round.
 if os.environ.get('Htail'):
  for ids,gl,gh,slope,cv in rt['residual_cuts']():
   if not slope:continue
   cap=rt['capH'](j['refined'](ids),wb(gl)[0],wb(gh)[1],d*slope,1)
   nres=n0-float(sum(L[k]*v for k,v in ids));m=T(ids)*(G>=gl)*(G<=gh)
   tail=(R+nres)>=float(d*slope)-1e-12
   near=np.where((m!=0)&(abs(R+nres-float(d*slope))<=1e-12))[0]
   for i in near:
    _,n,w,r,z=pts[i];tail[i]=(r+sum((n[k]-dict(ids).get(k,0))*L[k] for k in range(len(L))))>=d*slope
   add(('Htail',ids,gl,gh,slope),cap,m*tail)
 print('rows',len(rs),Counter(lab[0] for lab,cv in labels),'columns',len(pts),flush=True)
 CC=rs+labels;As=vstack([As]+out,format='csr');sc=[max(abs(cv),F(1,10**7)) for lab,cv in CC]
 As=diags([1/float(q) for q in sc])@As;CC=[(lab,cv/q) for (lab,cv),q in zip(CC,sc)]
 return E,vstack([A,As],format='csr'),cut0+CC,aux

def solve(E,A,cuts):
 # Absolute normalized slack, except rows whose cap is identically zero.
 n=E.shape[1];u=np.array([float(v[-1]) for v in cuts]);sc=np.where(abs(u)<1e-14,0.,np.maximum(1e-6,abs(u)))
 U=hstack([A,csr_matrix(sc[:,None])],format='csr')
 return linprog(np.r_[np.zeros(n),-1.],A_eq=hstack([E,csr_matrix((len(eq),1))]),b_eq=b0['mid'],A_ub=U,b_ub=u,bounds=[(0,None)]*n+[(None,1)],method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})

def search():
 filenames=['gold-continuum-euler-mid','gold-expanded-cones-both-mid','gold-harmonic-transport-mid','gold-continuum-joint-mid']
 p0=b0['makepts'](int(os.environ.get('SAMPLE','400')));rng=np.random.default_rng(202612302210);nmax=int(os.environ.get('NMAX','20000'))
 prev=[b0['point'](p[:5]) for fp in filenames if (root/(fp+'.json')).exists() for p in json.load(open(root/(fp+'.json')))['points']]
 if len(p0)>nmax:p0=[p0[i] for i in sorted(rng.choice(len(p0),nmax,replace=False))]
 pts=list(dict.fromkeys(prev+b0['old']+p0));pts=[p for p in pts if b0['valid'](p) and p[3]>=d/80]
 print('candidate patterns',len(set((p[0],p[1]) for p in pts)),flush=True)
 E,A,cuts,aux=static(pts);print('matrix',A.shape,'nnz',A.nnz,'memory MB',A.data.nbytes/1e6,flush=True)
 # Keep the complete static matrix, but add only its violated rows.
 # Deterministic row generation avoids costly 7k-row dual-simplex starts.
 if os.environ.get('ROWGEN'):
  Ac=A;allcuts=cuts
  active=list(range(len(b0['readcuts']())+len(j['rows']())))
  m0=np.array([float(v[-1]) for v in cuts]);sc0=np.where(abs(m0)>1e-14,np.maximum(abs(m0),1e-6),0.)
  for rit in range(50):
   sol=solve(E,Ac[active], [allcuts[i] for i in active])
   print('rowgen',rit,len(active),'LP',sol.success,sol.x[-1] if sol.success else sol.message,flush=True)
   if not sol.success or sol.x[-1]<-1e-7:break
   slack=m0-Ac@sol.x[:-1]-sc0*sol.x[-1]
   idx=np.argsort(slack)
   aset=set(active);new=[i for i in idx if slack[i]<-1e-8 and i not in aset][:150]
   print('worst static slack',float(min(slack)),'new',len(new), flush=True)
   if not new:break
   active+=new
 else:sol=solve(E,A,cuts)
 print('static LP',sol.success,sol.x[-1] if sol.success else sol.message,flush=True)
 if not sol.success:return
 def save_mid(fn,sol):
  w=sol.x[:-1];nz=np.where(w>1e-12)[0];print('positive support',len(nz), 'eq residual',max(abs(E@w-b0['mid'])),'min slack',min(np.array([float(v[-1]) for v in cuts])-A@w),flush=True)
  json.dump({'points':[b0['dumppt'](pts[i])+[str(F(round(float(w[i])*10**15),10**15))] for i in nz],'margin':float(sol.x[-1])},open(root/fn,'w'))
 save_mid('gold-all-cuts-static-mid'+os.environ.get('TAG','')+'.json',sol)
 if sol.x[-1]<-1e-7:
  if os.environ.get('ROWGEN'):
   A=Ac[active];cuts=[allcuts[i] for i in active]
  dual=np.array(sol.ineqlin.marginals);idx=sorted(np.where(abs(dual)>1e-6)[0],key=lambda t:-abs(dual[t]))
  print('active dual rows',len(idx));print([(str(cuts[i][:-1]),float(dual[i])) for i in idx[:30]],flush=True)
  return
 # PSD groups: all positive jumps plus old thresholds. Strict target only if
 # feasible; finite precision is never treated as certification.
 if os.environ.get('STATIC_ONLY'):return
 w=sol.x[:-1];allth=set();seen=set(cuts);tar=float(os.environ.get('PSDTAR','.00002'))
 gsproj=s['mdat'](s['groups']('proj'),aux)
 for it in range(30):
  th=set(p[3]/d for p in [pts[i] for i in np.where(w>1e-10)[0]]+b0['old'] if 0<p[3]/d<=1)|{F(1)}
  if not th<=allth:
   allth|=th;spec=e['lo_groups']([(0,(),F(0),dc*d,F(0)) for dc in allth],'euler')
   gs=s['mdat'](spec,aux)+gsproj
  worst,cnt,new=s['directions'](w,gs,tar)
  print('PSD iter',it,'worst',worst,'violations',cnt,'cuts',len(cuts),flush=True)
  if worst>tar*.9:
   save_mid('gold-all-cuts-cones-mid'+os.environ.get('TAG','')+'.json',sol);return
  new=[(v,c,k) for v,c,k in sorted(new,key=lambda x:x[0])[:250] if k not in seen]
  if not new:break
  seen.update(k for v,c,k in new);cuts.extend(k for v,c,k in new);A=vstack([A]+[c for v,c,k in new],format='csr')
  sol=solve(E,A,cuts);print('PSD LP',sol.success,sol.x[-1] if sol.success else sol.message,flush=True)
  if not sol.success or sol.x[-1]<-1e-7:return
  w=sol.x[:-1]
if __name__=='__main__':search()
