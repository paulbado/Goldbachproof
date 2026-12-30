"""Exact positivity and interval-equality certificate for enlarged-support
outer constraint witnesses. Floating LP only proposes weights. Rational
Neumann row sums and PSD principal minors certify the final result.
"""
from pathlib import Path
from fractions import Fraction as F
from math import prod
import runpy,sys,json,ast
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,hstack,vstack,eye
from scipy.linalg import qr
root=Path(__file__).resolve().parent
s=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-expanded-cones.py'))
b0=s['b0'];eq=s['eq'];mid=s['mid'];d=s['d'];src=s['src'];nd=len(eq)
old=b0['old'];oldcuts=b0['readcuts']()
def prior_counterpoint():
 # Interior point for the bin exponent sum; no endpoint ambiguity.
 p=(5,(3,3,1,0,0,0,0,1,0),F(5,3),F(2,3)-F(1,10000),F(59,9))
 assert b0['valid'](p)
 du=b0['du'];y={ast.literal_eval(lab):F(v) for lab,v,lo,hi in du['eq']}
 Y=[y.get(lab,F(0)) for lab,_,_ in eq]
 nu=[F(v[-1]) for v in du['cuts']]
 q=sum(y*v for y,v in zip(Y,b0['ecol'](p)))+sum(n*v for n,v in zip(nu,b0['ucol'](p,oldcuts)))
 assert q<-580
 print('exact old-dual counterpoint',float(q),b0['dumppt'](p),flush=True)
def mix_raw(raw,mode):
 # The old equality-only witness is mixed with small weight to preserve
 # an invertible equality basis. Exact verification below checks every row.
 eps=F(1,10000);prior=src['data']
 W={b0['point'](p[:5]):F(p[-1])*(1-eps) for p in raw}
 for p,row in zip(old,prior['columns']):
  if b0['valid'](p):W[p]=W.get(p,0)+eps*F(row[-1])
 ix={p:i for i,p in enumerate(W)};oi={p:i for i,p in enumerate(old)}
 basis=[ix[old[j]] for j in prior['basis']]
 out={'mode':mode,'points':[[oi[p],str(v)] if p in oi else b0['dumppt'](p)+[str(v)] for p,v in W.items()],'basis':basis}
 path=root/f'chatgpt-2026-12-30-wall-II-expanded-{mode}-witness.json'
 json.dump(out,open(path,'w'),separators=(',',':'))
 return path
def prepare(raw,mode):
 pts=[b0['point'](x[:5]) for x in raw]
 assert all(b0['valid'](p) for p in pts)
 # mix with old strictly positive equality support for full rank if needed;
 # previous equality witness was exactly verified, and positive slack of
 # enlarged solution permits sufficiently small mixing.
 pts=list(dict.fromkeys(pts+old))
 E,A,aux=b0['matrices'](pts,oldcuts)
 caps=np.array([float(v[-1]) for v in oldcuts])
 cuts=oldcuts[:]
 if mode!='cuts':
  g=s['mdat'](s['groups'](mode),aux)
 # Max-min positive support with common relative slack to old cuts; add
 # separating PSD directions for optional full group witness.
 n=len(pts)
 EE=hstack([E,csr_matrix((nd,1))])
 W0=hstack([-eye(n,format='csr'),csr_matrix(np.ones((n,1)))])
 for it in range(20):
  # preserve strict margin across all stored cuts
  UU=hstack([A,csr_matrix((A.shape[0],1))])
  sol=linprog(np.r_[np.zeros(n),-1.],A_eq=EE,b_eq=mid,A_ub=vstack([UU,W0],format='csr'),b_ub=np.r_[caps*.999,np.zeros(n)],bounds=(0,None),method='highs',options={'dual_feasibility_tolerance':1e-10,'primal_feasibility_tolerance':1e-10})
  print('positive LP',it,sol.success,sol.x[-1] if sol.success else sol.message,flush=True)
  if not sol.success:return
  w=sol.x[:-1]
  if mode=='cuts':break
  worst,cnt,new=s['directions'](w,g,0.000002)
  print('positivity refinement',worst,cnt,len(new),flush=True)
  if worst>=0.000001:break
  new=sorted(new,key=lambda p:p[0])[:250]
  A=vstack([A]+[p[1] for p in new],format='csr')
  caps=np.r_[caps,[float(p[2][-1]) for p in new]]
 else:return
 if min(w)<=0:return
 # choose full-rank basis weighted for numerical condition
 EM=E.toarray(); M=EM/np.maximum(np.linalg.norm(EM,axis=1),1e-30)[:,None]
 _,rr,piv=qr(M*np.sqrt(w)[None,:],pivoting=True,mode='economic')
 basis=[int(i) for i in piv[:nd]]
 weights=[F(round(float(v)*10**15),10**15) for v in w]
 assert min(weights)>0
 out={'mode':mode,'points':[b0['dumppt'](p)+[str(v)] for p,v in zip(pts,weights)],'basis':basis}
 path=root/f'chatgpt-2026-12-30-wall-II-expanded-{mode}-witness.json'
 json.dump(out,open(path,'w'),separators=(',',':'))
 return path
def det3(M):
 a,b,c=M[0];_,d,e=M[1];_,_,f=M[2]
 return a*d*f+2*b*c*e-a*e*e-d*c*c-f*b*b
def verify(path):
 data=json.load(open(path));mode=data['mode'];pts=[old[x[0]] if len(x)==2 else b0['point'](x[:5]) for x in data['points']];weights=[F(x[-1]) for x in data['points']];basis=data['basis']
 assert len(set(pts))==len(pts) and all(b0['valid'](p) for p in pts) and min(weights)>0 and len(set(basis))==nd
 E=[b0['ecol'](p) for p in pts]
 diff=[(lo+hi)/2-sum(w*e[i] for w,e in zip(weights,E)) for i,(_,lo,hi) in enumerate(eq)]
 rad=[(hi-lo)/2 for _,lo,hi in eq]
 B=np.array([E[j] for j in basis],dtype=float).T
 M=np.linalg.inv(B)
 # rounded inverse; independent exact certification of linear correction
 MM=[[F(round(float(v)*10**14),10**14) for v in row] for row in M]
 sparse=[[(i,v) for i,v in enumerate(E[j]) if v] for j in basis]
 rho=F(0);beta=F(0)
 for i,j in enumerate(basis):
  row=MM[i]
  rho=max(rho,sum(abs(F(i==k)-sum(row[t]*v for t,v in col))*weights[l] for k,(l,col) in enumerate(zip(basis,sparse)))/weights[j])
  beta=max(beta,(abs(sum(v*r for v,r in zip(row,diff)))+sum(abs(v)*r for v,r in zip(row,rad)))/weights[j])
 assert rho<1 and beta<1-rho
 q=beta/(1-rho)
 print('verified correction rho',float(rho),'beta',float(beta),'ratio',float(q),'positive margin',float(min(weights)*(1-q)),flush=True)
 Bset=set(basis)
 # interval upper rows: nonnegative U, so correction error <= q*sum_basis w U.
 ul=[b0['ucol'](p,oldcuts) for p in pts]
 sl=[]
 for j,cut in enumerate(oldcuts):
  upper=sum(w*row[j]*(1+q if i in Bset else 1) for i,(w,row) in enumerate(zip(weights,ul)))
  assert upper<=cut[-1],(j,float(upper-cut[-1]))
  sl.append((cut[-1]-upper)/max(cut[-1],F(1,10**20)))
 print('verified old cut relative slack',float(min(sl)),len(sl),flush=True)
 if mode!='cuts':
  count=0;min_ratio=None
  # Compute upper enclosure of Gram on corrected weights; the added
  # error is PSD bounded by q times the positive basis Gram. Exact minors.
  if mode in ('euler','grid'):
   lower=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-continuum-monotonic.py'))
   gs=lower['lo_groups'](pts,mode)
  else: gs=s['groups']('split')+s['groups']('proj') if mode=='both' else s['groups'](mode)
  for ids,end,dc,rr,ref in gs:
   M0=[[F(0)]*3 for _ in range(3)]
   for i,(pt,w) in enumerate(zip(pts,weights)):
    g,n,ww,r,z=pt
    if (end is not None and g>end) or r/d>dc:continue
    T=b0['tupleT'](n,ids)
    if not T:continue
    v=(F(1),r/d,z);k=w*T*(1+q if i in Bset else 1)
    for j in range(3):
     for l in range(j+1):M0[j][l]+=k*v[j]*v[l]
   x,y,z,u,v,f=rr;R=[[x,y,z],[y,u,v],[z,v,f]]
   S=[[R[i][j]-M0[max(i,j)][min(i,j)] for j in range(3)] for i in range(3)]
   # principal minors sufficient for symmetric PSD (strict is tested).
   mins=[S[j][j] for j in range(3)]+[S[i][i]*S[j][j]-S[i][j]**2 for i,j in [(0,1),(0,2),(1,2)]]+[det3(S)]
   assert min(mins)>0,(ids,end,dc,[float(x) for x in mins])
   count+=1
   rat=det3(S)/det3(R)
   if min_ratio is None or rat<min_ratio:min_ratio=rat
  print('verified full finite PSD group count',count,'minimum determinant ratio',float(min_ratio),flush=True)
 # Check inherited completion H rows with outward target endpoints.
 # A positive robust violation excludes this witness as full-model completion.
 out=[];hinward=[];K=b0['K'];h=b0['h'];L=b0['L'];U=b0['U']
 for lab,lo,hi in eq:
  if lab[0]!='T':continue
  ids=lab[1];cc=dict(ids)
  sl=sum(L[j]*v for j,v in ids);sh=sum(U[j]*v for j,v in ids)
  vl=vu=el=eu=F(0)
  for i,(pt,w) in enumerate(zip(pts,weights)):
   g,n,ww,r,z=pt;T=b0['tupleT'](n,ids)
   if not T:continue
   if g!=5:ll=uu=K-ww
   else:
    ll=sum(L[j]*(n[j]-cc.get(j,0)) for j in range(len(L)) if L[j]>h-sl)
    uu=sum(U[j]*(n[j]-cc.get(j,0)) for j in range(len(L)) if U[j]>h-sh)+(r if d>h-sh else 0)
   vl+=T*w*ll;vu+=T*w*uu
   if i in Bset:el+=T*w*ll;eu+=T*w*uu
  hinward.extend([(K-h)*lo-vl-q*el,vu-q*eu-(K-h)*hi])
  if vl-q*el>(K-h)*hi:out.append((float(vl-q*el-(K-h)*hi),'Hlo',ids))
  if vu+q*eu<(K-h)*lo:out.append((float((K-h)*lo-vu-q*eu),'Hhi',ids))
 print('robust violations of inherited H rows (not included in search)',len(out),sorted(out,reverse=True)[:10],flush=True)
 if mode=='euler':
  assert len(hinward)==82 and min(hinward)>F(287,10**6)
  print('VERIFIED all 82 inherited H completion rows, inward slack',float(min(hinward)),flush=True)
 print('VERIFIED',path.name,mode,'positive columns',len(pts),'distinct patterns',len(set((p[0],p[1]) for p in pts)),flush=True)
if __name__=='__main__':
 if sys.argv[1]=='verify':prior_counterpoint();verify(Path(sys.argv[2]))
 elif sys.argv[1]=='mix':
  mode=sys.argv[2];kind=mode
  raw=json.load(open(root/(f'gold-continuum-{mode}-mid.json' if mode in ('euler','grid') else f'gold-expanded-cones-{kind}-mid.json')))['points']
  verify(mix_raw(raw,mode))
 else:
  mode=sys.argv[1]
  raw=json.load(open(root/('gold-expanded-base-mid.json' if mode=='cuts' else f'gold-expanded-cones-{mode}-mid.json')))['points']
  path=prepare(raw,mode)
  if path:verify(path)
