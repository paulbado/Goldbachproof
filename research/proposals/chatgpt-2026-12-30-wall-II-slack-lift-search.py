"""Direct common-slack lift (finite point search), no extrapolation."""
import json,os,runpy,numpy as np
from pathlib import Path
from fractions import Fraction as F
from scipy.sparse import csr_matrix,hstack,vstack
from scipy.optimize import linprog
root=Path(__file__).resolve().parent
a=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-all-cuts-search.py'))
f=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-shared-bin-flow.py'))
b0=f['b0'];D=f['D'];targets=f['targets'];slack=f['slack'];d=f['d'];h=f['h'];U=f['U'];L=f['L'];eq=f['eq'];j=f['j']
def target_mixed():
 ans=[]
 for ids,k,lo,hi in targets():
  t1=sum(U[j]*v for j,v in ids)+U[k]
  if t1+d<h:
   ans.extend([(ids,k,'R',lo*d,hi*d),(ids,k,'Z',lo/2,hi/2)])
  if t1+2*d<h:
   ans.extend([(ids,k,'R2',lo*3*d*d/2,hi*3*d*d/2),(ids,k,'RZ',lo*5*d/6,hi*5*d/6),(ids,k,'Z2',lo/2,hi/2)])
 return ans
def fact(p,typ):
 _,_,w,r,z=p
 return {'1':F(1),'R':r,'Z':z,'R2':r*r,'RZ':r*z,'Z2':z*z}[typ]
def mkpts():
 names=['gold-continuum-euler-mid','gold-expanded-cones-both-mid','gold-harmonic-transport-mid','gold-continuum-joint-mid','gold-all-cuts-static-mid-rowgen','gold-shared-flow-intermediate']
 p0=b0['makepts'](int(os.environ.get('SAMPLE','200')));rng=np.random.default_rng(202612302210);nmax=int(os.environ.get('NMAX','8500'))
 prev=[b0['point'](p[:5]) for fp in names if (root/(fp+'.json')).exists() for p in json.load(open(root/(fp+'.json')))['points']]
 if len(p0)>nmax:p0=[p0[i] for i in sorted(rng.choice(len(p0),nmax,replace=False))]
 pts=list(dict.fromkeys(prev+(b0['old']+p0 if not os.environ.get('REDUCED') else [])));return [p for p in pts if b0['valid'](p) and p[3]>=d/80]
def run():
 pts=mkpts();E,A,allcuts,aux=a['static'](pts);N,G,W,R,Z,V,T,mask=aux;m=len(pts)
 # y_i,j = mass_i * exponent slack_i,j.
 pairs=[(i,k) for i,p in enumerate(pts) if slack(p)>0 for k,v in enumerate(p[1]) if v>0];l=len(pairs)
 idx=np.array([i for i,k in pairs]);ks=np.array([k for i,k in pairs]);rs=np.flatnonzero(np.array([slack(p)>0 for p in pts]));imap={i:t for t,i in enumerate(rs)}
 joint=csr_matrix((np.ones(l),([imap[i] for i in idx],np.arange(l))),shape=(len(rs),l));mass=csr_matrix(([-float(slack(pts[i])) for i in rs],(np.arange(len(rs)),rs)),shape=(len(rs),m));F0=hstack([mass,joint])
 caps=csr_matrix(([-float(D[k]*pts[i][1][k]) for i,k in pairs],(np.arange(l),idx)),shape=(l,m));cap=hstack([caps,csr_matrix((np.ones(l),(np.arange(l),np.arange(l))),shape=(l,l))])
 tar0=[(ids,k,'1',lo,hi) for ids,k,lo,hi in targets()]+(target_mixed() if os.environ.get('MIX') else [])
 Tar=[]
 for ids,k,typ,lo,hi in tar0:
  vec=np.zeros(l);ii=np.flatnonzero(ks==k);v=T(ids)[idx[ii]]*np.array([float(fact(pts[i],typ)) for i in idx[ii]])/float((lo+hi)/2);vec[ii]=v;Tar.append(csr_matrix(vec.reshape(1,-1)))
 M=vstack(Tar,format='csr');Ee=vstack([hstack([E,csr_matrix((E.shape[0],l))]),F0,hstack([csr_matrix((M.shape[0],m)),M])]);ee=np.r_[b0['mid'],np.zeros(len(rs)),np.ones(M.shape[0])]
 cv=np.array([float(c[-1]) for c in allcuts]);scale=np.where(abs(cv)<1e-14,0.,np.maximum(abs(cv),1e-6));active=list(range(len(b0['readcuts']())+len(j['rows']())))
 # Include all previous close rows initially only if desired.
 print('lift points',m,'assignment vars',l,'joint rows',len(rs),'moment rows',M.shape[0],flush=True)
 for it in range(28):
  Ap=vstack([hstack([A[active],csr_matrix((len(active),l)),csr_matrix(scale[active,None])]),hstack([cap,csr_matrix((l,1))])],format='csr');rhs=np.r_[cv[active],np.zeros(l)]
  cc=np.r_[np.zeros(m+l),-1.]
  sol=linprog(cc,A_eq=hstack([Ee,csr_matrix((Ee.shape[0],1))]),b_eq=ee,A_ub=Ap,b_ub=rhs,bounds=[(0,None)]*(m+l)+[(None,1)],method='highs',options={'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8})
  print('joint direct LP',it,len(active),sol.success,sol.x[-1] if sol.success else sol.message,flush=True)
  if not sol.success:return
  w=sol.x[:m];y=sol.x[m:m+l];v=cv-A@w-scale*sol.x[-1];aset=set(active);new=[i for i in np.argsort(v) if v[i]<-1e-7 and i not in aset][:180]
  print('all static slack',float(min(cv-A@w)),'normalized margin',float(min(v)),'new',len(new),'positive',sum(w>1e-12),flush=True)
  if not new or min(cv-A@w)>1e-8:
   zz=np.zeros((m,len(D)))
   for (i,k),t in zip(pairs,y):zz[i,k]=t
   json.dump({'points':[b0['dumppt'](pts[i])+[str(F(round(float(w[i])*10**15),10**15))] for i in np.flatnonzero(w>1e-12)],'allocations':[list(map(str,zz[i])) for i in np.flatnonzero(w>1e-12)],'margin':float(sol.x[-1]),'mix':bool(os.environ.get('MIX'))},open(root/('gold-slack-lift-'+('mixed' if os.environ.get('MIX') else 'first')+'-mid.json'),'w'));return
  if sol.x[-1]<-1e-6:return
  active+=new
if __name__=='__main__':run()
