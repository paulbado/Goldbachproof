"""Exact verification of the linear transport relaxation (not Gram cones)."""
from fractions import Fraction as F
from pathlib import Path
import runpy,json,numpy as np,sys
from scipy.linalg import qr
root=Path(__file__).resolve().parent
t=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-harmonic-transport-lp.py'));j=t['j'];b0=t['b0'];d=t['d'];eq=t['eq'];nd=len(eq)
path=root/'chatgpt-2026-12-30-wall-II-harmonic-transport-witness.json'
if len(sys.argv)==1:
 D=json.load(open(root/'gold-harmonic-transport-mid.json'));pts=[b0['point'](p[:5]) for p in D['points']];W=[F(p[-1]) for p in D['points']]
 E=np.array([b0['ecol'](p) for p in pts],dtype=float).T
 _,rr,piv=qr(E/np.maximum(np.linalg.norm(E,axis=1),1e-30)[:,None]*np.sqrt(np.array(W,dtype=float))[None,:],pivoting=True,mode='economic')
 basis=list(map(int,piv[:nd]));json.dump({'points':D['points'],'basis':basis},open(path,'w'),separators=(',',':'))
D=json.load(open(path if len(sys.argv)==1 else sys.argv[1]));pts=[b0['point'](p[:5]) for p in D['points']];W=[F(p[-1]) for p in D['points']];basis=D['basis']
assert len(set(pts))==len(pts) and min(W)>0 and all(b0['valid'](p) for p in pts) and len(set(basis))==nd
E=[b0['ecol'](p) for p in pts]
diff=[(lo+hi)/2-sum(w*e[i] for w,e in zip(W,E)) for i,(_,lo,hi) in enumerate(eq)]
rad=[(hi-lo)/2 for _,lo,hi in eq]
B=np.array([E[k] for k in basis],dtype=float).T;M=np.linalg.inv(B)
MM=[[F(round(float(v)*10**14),10**14) for v in row] for row in M];sparse=[[(i,v) for i,v in enumerate(E[k]) if v] for k in basis]
rho=F(0);beta=F(0)
for i,k in enumerate(basis):
 row=MM[i]
 rho=max(rho,sum(abs(F(i==j)-sum(row[t]*v for t,v in col))*W[l] for j,(l,col) in enumerate(zip(basis,sparse)))/W[k])
 beta=max(beta,(abs(sum(v*r for v,r in zip(row,diff)))+sum(abs(v)*r for v,r in zip(row,rad)))/W[k])
assert rho<1 and beta<1-rho
q=beta/(1-rho);Bs=set(basis);err=[w*q if i in Bs else F(0) for i,w in enumerate(W)]
print('correction rho beta q',float(rho),float(beta),float(q),'min weight',float(min(W)*(1-q)),flush=True)
stats=[]
r=j['rows']()
for lab,cv in r:
 co=[j['coef'](lab,p) for p in pts];sl=cv-sum(w*x+er*abs(x) for w,x,er in zip(W,co,err))
 assert sl>=0,(lab,float(sl));stats.append(sl)
print('inherited scalar rows',len(stats),float(min(stats)),flush=True)
cuts=b0['readcuts']();ul=[b0['ucol'](p,cuts) for p in pts];stats=[]
for k,cut in enumerate(cuts):
 sl=cut[-1]-sum((w+er)*row[k] for w,er,row in zip(W,err,ul));assert sl>=0;stats.append(sl)
print('old cut rows',len(stats),float(min(stats)),flush=True)
stats=[];cache={}
for (ids,gl,gh,slope),cv in t['caps']():
 if ids not in cache:cache[ids]=[(g,r/d,b0['tupleT'](n,ids),w,er) for (g,n,ww,r,z),w,er in zip(pts,W,err) if g<5 and b0['tupleT'](n,ids)]
 upper=sum(T*(w*(x-slope)+er*abs(x-slope)) for g,x,T,w,er in cache[ids] if gl<=g<=gh)
 sl=cv-upper;assert sl>=0,(ids,gl,gh,float(slope),float(sl));stats.append(sl)
print('EXACT transport rows',len(stats),'min slack',float(min(stats)),'positive points',len(pts),'eq',len(eq),flush=True)
