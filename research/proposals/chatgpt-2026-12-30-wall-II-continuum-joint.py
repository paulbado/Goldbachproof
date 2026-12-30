"""Test simultaneous continuum-split lower cap, projected PSD, and
all inherited conditional CDF / stop-loss / H rows. The LP is a search only."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter
from math import prod
import runpy, numpy as np, json, sys, os
from scipy.sparse import csr_matrix,vstack
from scipy.linalg import qr
root=Path(__file__).resolve().parent
e=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-continuum-monotonic.py'))
s=e['s'];b0=e['b0'];d=e['d'];eq=b0['eq'];h=b0['h'];K=b0['K'];L=b0['L'];U=b0['U'];nbw=b0['nbw'];wb=b0['wb']
c=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-conditional-cdf-pattern.py'))
up=c['upgrid'];logb=c['logb'];uppercap=c['uppercap'];local_cap=c['local_cap']
step=d/8
@lru_cache(None)
def refined(ids):
 out={0:F(1)};den=1
 for j,n in ids:
  den*=prod(range(1,n+1))
  for _ in range(n):
   tmp=Counter()
   for t,w in out.items():
    for i in range(8):
     tmp[t+(j+1)*8+i]+=w*up(logb((L[j]+(i+1)*step)/(L[j]+i*step))[1])
   out={t:up(w) for t,w in tmp.items()}
 return [(t*step,up(w/den)) for t,w in out.items()]
def cap(on,wl,wh):
 return up(sum(w*local_cap(t,wl,wh) for t,w in on))
def rows():
 ans=[]
 for lab,lo,hi in eq:
  if lab[0]!='T':continue
  ids=lab[1];sl=sum(L[j]*v for j,v in ids);sh=sum(U[j]*v for j,v in ids)
  on=refined(ids)
  ans.extend([(('Hlo',ids),(K-h)*lo),(('Hhi',ids),-(K-h)*hi)])
  if sl<b0['b']:
   rr=(h-sl)/(2*(b0['b']-sl));prev=F(1)
   if rr>1:
    gl,gu=[1+x for x in logb(rr)];ml,mu=logb(min(F(2),rr))
    prev=1/gl-ml**2/(gu**2*(mu**2+4*mu+2))
    prev=min([prev]+[F(v) for r,v in [('1.1','.848323527213'),('1.2','.726423525469'),('1.5','.596673680315'),('2','.479139235898'),('3','.357334868398'),('4','.291048012904'),('10','.164275125196')] if F(r)<rr])
   fcap=up(sum(w*uppercap(t,b0['b']) for t,w in on))
   ans.append((('Sgap',ids),min(hi,fcap,hi*prev)))
  for gl in range(nbw):
   wl=wb(gl)[0]
   for gh in range(gl,nbw):
    wh=wb(gh)[1]
    if sl>=wh:continue
    cv=cap(on,wl,wh)
    ov=2*logb((h-max(wl,sl))/(h-wh))[1]*hi
    ans.append((('Sloc',ids,gl,gh),min(cv,ov)))
    if gl==gh:
     dz=(wh-wl)/8
     ans.append((('Ssl',ids,gl,gh),up(sum(cap(on,wl,wl+i*dz)*dz for i in range(1,9)))))
 return ans
def coef(lab,pt):
 g,n,w,r,z=pt;typ,ids=lab[:2];T=b0['tupleT'](n,ids)
 if not T:return F(0)
 if typ=='Sgap':return F(T*(g!=nbw))
 if typ=='Sloc':return F(T*(lab[2]<=g<=lab[3]))
 if typ=='Ssl':return T*(wb(lab[3])[1]-w)*F(lab[2]<=g<=lab[3])
 sl=sum(L[j]*v for j,v in ids);sh=sum(U[j]*v for j,v in ids);cc=dict(ids)
 if g==nbw:
  ll=sum((n[j]-cc.get(j,0))*L[j] for j in range(len(L)) if L[j]>h-sl)
  uu=sum((n[j]-cc.get(j,0))*U[j] for j in range(len(L)) if U[j]>h-sh)+(r if d>h-sh else 0)
 else:ll=uu=K-w
 return T*(ll if typ=='Hlo' else -uu)
def matrix(rs,aux):
 N,G,W,R,Z,V,T,mask=aux;out=[]
 for lab,cap in rs:
  typ,ids=lab[:2];t=T(ids)
  if typ=='Sgap':v=t*(G!=nbw)
  elif typ=='Sloc':v=t*(G>=lab[2])*(G<=lab[3])
  elif typ=='Ssl':v=t*(G>=lab[2])*(G<=lab[3])*(float(wb(lab[3])[1])-W)
  else:
   sl=sum(L[j]*v for j,v in ids);sh=sum(U[j]*v for j,v in ids);cc=dict(ids)
   l=np.zeros(len(G));u=np.zeros(len(G))
   for j in range(len(L)):
    nn=N[:,j].astype(float)-cc.get(j,0)
    if L[j]>h-sl:l+=float(L[j])*nn
    if U[j]>h-sh:u+=float(U[j])*nn
   if d>h-sh:u+=R
   v=t*np.where(G==nbw,l,float(K)-W) if typ=='Hlo' else -t*np.where(G==nbw,u,float(K)-W)
  out.append(csr_matrix(v.reshape(1,-1)))
 return vstack(out,format='csr')
def search():
 # reuse fully expanded 12k candidates
 prev=json.load(open(root/'gold-continuum-euler-mid.json'))['points']
 prev2=json.load(open(root/'gold-expanded-cones-both-mid.json'))['points']
 initial=[b0['point'](p[:5]) for p in prev+prev2]
 p0=b0['makepts'](250);rng=np.random.default_rng(202612301811);nmax=12000
 if len(p0)>nmax:p0=[p0[i] for i in sorted(rng.choice(len(p0),nmax,replace=False))]
 pts=list(dict.fromkeys(initial+b0['old']+p0))
 pts=[p for p in pts if b0['valid'](p) and p[3]>=d/80]
 cut0=b0['readcuts']();E,A,aux=b0['matrices'](pts,cut0)
 rs=rows();As=matrix(rs,aux);print('static constraints',len(rs),Counter(lab[0] for lab,cv in rs),'columns',len(pts),flush=True)
 # normalize negative-cap rows by their magnitude; absolute scale other rows.
 rsn=[(lab,cv/max(abs(cv),F(1,10**8))) for lab,cv in rs]
 from scipy.sparse import diags
 As=diags([1/float(max(abs(cv),F(1,10**8))) for lab,cv in rs])@As
 A=vstack([A,As],format='csr');cuts=cut0+rsn
 ix={p:i for i,p in enumerate(pts)};w=np.zeros(len(pts))
 for row in prev:
  p=b0['point'](row[:5])
  if p in ix:w[ix[p]]=float(F(row[-1]))
 allth=set();seen=set(cuts);tar=.00002
 gsproj=s['mdat'](s['groups']('proj'),aux)
 print('projected groups',len(gsproj),flush=True)
 for it in range(30):
  pos=[pts[i] for i in np.where(w>1e-10)[0]]
  th=set(p[3]/d for p in pos+b0['old'] if 0<p[3]/d<=1)|{F(1)}
  if not th<=allth:
   allth|=th
   spec=e['lo_groups']([(0,(),F(0),dc*d,F(0)) for dc in allth],'euler')
   gs=s['mdat'](spec,aux)+gsproj
  worst,cnt,new=s['directions'](w,gs,tar)
  static_min=min(np.array([float(cv) for lab,cv in rsn])-As@w)
  print('iter',it,'PSD worst',worst,'count',cnt,'static slack',static_min,'cuts',len(cuts),flush=True)
  if worst>tar*.9 and static_min>0:
   json.dump({'mode':'joint','points':[b0['dumppt'](pts[j])+[str(F(round(float(w[j])*10**15),10**15))] for j in np.where(w>1e-12)[0]],'worst':worst},open(root/'gold-continuum-joint-mid.json','w'))
   print('strict simultaneous witness proposed',flush=True);return
  new=[(v,c,k) for v,c,k in sorted(new,key=lambda x:x[0])[:250] if k not in seen]
  seen.update(k for v,c,k in new);cuts.extend(k for v,c,k in new);A=vstack([A]+[c for v,c,k in new],format='csr')
  sol=b0['LP'](E,A,cuts);print('LP',sol.success,sol.x[-1] if sol.success else sol.message,flush=True)
  if not sol.success or sol.x[-1]<0:return
  w=sol.x[:-1]
if __name__=='__main__':search()
