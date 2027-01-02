"""Exact row certificates for mixed tiny-bin moment and selected harmonic slack.
Floating LP only proposes rational signed multipliers; proof via greedy supports.
"""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter
from math import factorial
import runpy,sys,json,os,numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,vstack,hstack
root=Path(__file__).resolve().parent
s=runpy.run_path(str(root/'chatgpt-2026-12-30-wall-II-slack-lift-search.py'))
f=s['f'];b0=s['b0'];j=s['j'];d=s['d'];h=s['h'];L=s['L'];U=s['U'];D=s['D'];fact=s['fact'];step=d/8;wb=b0['wb'];slack=s['slack'];T=b0['tupleT']
@lru_cache(None)
def weighted_cells(ids,k):
 # tuple lower exponent sum; upper harmonic mass times selected bin slack sum.
 den=1;out={0:(F(1),F(0))}
 for j0,n in ids:
  den*=factorial(n)
  for _ in range(n):
   tmp={}
   for t,(m,v) in out.items():
    for i in range(8):
     l=L[j0]+i*step;u=l+step;lm=j['up'](j['logb'](u/l)[1]);ss=u-L[j0] if j0==k else 0
     key=t+int(l/step);m0,v0=tmp.get(key,(F(0),F(0)));tmp[key]=(j['up'](m0+m*lm),j['up'](v0+(v+m*ss)*lm))
   out=tmp
 return [(k0*step,j['up'](v/den)) for k0,(m,v) in out.items()]
@lru_cache(None)
def selected():
 ret=[]
 for lab,lo,hi in f['eq']:
  if lab[0]!='T':continue
  ids=lab[1]
  for k,c in ids:
   on=weighted_cells(ids,k)
   for gl in range(5):
    for gh in range(gl,5):
     wl=wb(gl)[0];wh=wb(gh)[1];cap=F(0)
     for t,v in on:
      ll=max(wl,t)
      if ll<wh:cap+=v*2*j['logb']((h-ll)/(h-wh))[1]
     if cap>0:ret.append((ids,k,gl,gh,j['up'](cap)))
 return ret

def rowfactor(p,key):
 g,n,w,r,z=p
 ids,k,typ=key[:3]
 if typ=='sel':
  gl,gh=key[3:]
  return F(T(n,ids)*dict(ids)[k],n[k]) if gl<=g<=gh and n[k]>0 else F(0)
 return T(n,ids)*fact(p,typ)

def target_rows(mode):
 old=[((ids,k,'1'),lo,hi) for ids,k,lo,hi in f['targets']()]
 mixed=[((ids,k,typ),lo,hi) for ids,k,typ,lo,hi in s['target_mixed']()]
 return (old if 'old' in mode else [])+(mixed if 'mix' in mode else [])
def selected_rows(mode):
 return [((ids,k,'sel',gl,gh),cap) for ids,k,gl,gh,cap in selected()] if 'sel' in mode else []

def exact(rows,beta,pts):
 rhs=F(0);scores=[]
 for b,entry in zip(beta,rows):
  key,lo,hi=entry
  rhs+=b*(lo if b>=0 else hi)
 coeff=[]
 for p in pts:
  Q=[F(0)]*len(D)
  for b,(key,lo,hi) in zip(beta,rows):
   if b:Q[key[1]]+=b*rowfactor(p,key)
  coeff.append(f['greedy'](Q,p[1],slack(p)))
 return rhs,coeff

def separate(pts,weights,mode):
 eqrows=target_rows(mode);selrows=selected_rows(mode);eqn=len(eqrows);sn=len(selrows);print('rows old/mix',eqn,'selected',sn,flush=True)
 rows=eqrows+[(key,F(0),cap) for key,cap in selrows];pairs=[(i,k) for i,p in enumerate(pts) if slack(p)>0 and weights[i]>0 for k,v in enumerate(p[1]) if v>0];l=len(pairs);m=len(pts);ii=np.array([i for i,k in pairs]);ks=np.array([k for i,k in pairs]);ee=csr_matrix((np.ones(l),(ii,np.arange(l))),shape=(m,l))
 mats=[];sc=[]
 for key,lo,hi in rows:
  mid=(lo+hi)/2 if key[2]!='sel' else hi
  v=np.zeros(l);i0=np.flatnonzero(ks==key[1]);v[i0]=[float(rowfactor(pts[ii[k]],key)*weights[ii[k]]/mid) for k in i0];mats.append(csr_matrix(v.reshape(1,-1)));sc.append(mid)
 M=vstack(mats,format='csr');R=vstack([hstack([M,csr_matrix(-np.ones((len(rows),1)))]),hstack([-M[:eqn],csr_matrix(-np.ones((eqn,1)))] )],format='csr')
 sol=linprog(np.r_[np.zeros(l),1.],A_eq=hstack([ee,csr_matrix((m,1))]),b_eq=np.array([float(slack(p)) for p in pts]),A_ub=R,b_ub=np.r_[np.ones(len(rows)),-np.ones(eqn)],bounds=[(0,float(D[k]*pts[i][1][k])) for i,k in pairs]+[(0,None)],method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
 if not sol.success:print('LP error',sol.message);return
 mul=sol.ineqlin.marginals;bb=[F(round(float((mul[i]-(mul[len(rows)+i] if i<eqn else 0))/float(sc[i]))*10**9),10**9) for i in range(len(rows))]
 assert all(b<=0 for b in bb[eqn:]);lo,coef=exact(rows,bb,pts)
 print(mode,'min normalized error',sol.x[-1],'raw gap',float(lo-sum(p*q for p,q in zip(weights,coef))),'terms',sum(b!=0 for b in bb),flush=True)
 return rows,bb,lo,coef

def audit(path,mode):
 A=json.load(open(path));pts=[b0['point'](p[:5]) for p in A['points']];wd=[F(p[-1]) for p in A['points']];out=separate(pts,wd,mode)
 if out is None:return
 rows,bb,lo,coef=out;q=F(A.get('correction_bound','0'));err=sum(q*wd[i]*abs(coef[i]) for i in A.get('basis',[]));raw=sum(w*v for w,v in zip(wd,coef));print('target lower',float(lo),'support upper',float(raw+err),'correction-safe gap',float(lo-raw-err),flush=True)
 print('nonzero coefficients',[(str(key),str(b)) for b,(key,lo,hi) in zip(bb,rows) if b],flush=True)
 json.dump({'mode':mode,'terms':[(str(key),str(b),str(lo),str(hi)) for b,(key,lo,hi) in zip(bb,rows) if b],'target':str(lo),'raw':str(raw),'correction':str(err)},open(Path(path).stem+'-'+mode+'-cut.json','w'))
if __name__=='__main__':audit(sys.argv[1],sys.argv[2])
