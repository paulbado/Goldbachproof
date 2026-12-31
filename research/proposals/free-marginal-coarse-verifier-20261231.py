from itertools import combinations_with_replacement,product
from collections import defaultdict
from math import comb,factorial,log,prod
from fractions import Fraction as Q
nb=10;lo=Q(1,50);hi=Q(2499,10000);dx=(hi-lo)/nb
edges=[lo+(i+1)*dx for i in range(nb)]
basis=[()]+[(i,) for i in range(nb)]+[u for u in combinations_with_replacement(range(nb),2) if sum(edges[i] for i in u)<Q(1,4)]
vs=[[47,-6,-1,-14,-23,-17,2,12,5,-16,-21,3,-4,-4,4,10,6,-4,-12,-5,3,13,10,-2,-8,9,13,1,-9,2,-9],[49,-226,14,80,63,8,-26,-26,-21,-42,-3,71,90,53,27,23,19,-4,-33,-6,-46,-40,-21,-11,1,-33,-32,-13,4,-11,3],[-354,13,137,135,147,238,358,342,152,-163,-299,17,13,37,94,102,19,-104,-200,2,63,86,1,-128,-211,50,10,-129,-230,-79,-233]]
assert all(len(v)==len(basis)==31 for v in vs)
C=defaultdict(int)
for v in vs:
 for i,u in enumerate(basis):
  for j,z in enumerate(basis):
   cnt=[(u.count(k),z.count(k)) for k in range(nb)]
   for ov in product(*[range(min(o,p)+1) for o,p in cnt]):
    coef=v[i]*v[j];inds=[]
    for k,((o,p),t) in enumerate(zip(cnt,ov)):
     coef*=comb(o,t)*comb(p,t)*factorial(t)
     inds.extend([k]*(o+p-t))
    C[tuple(inds)]+=coef
C={k:val for k,val in C.items() if val}
import numpy as np
B=2_000_000_000; ns=2400;step=dx/ns
from math import lcm
D=lcm((step/2).denominator,lo.denominator)
def coord(x):
 z=x*D;assert z.denominator==1;return int(z)
stepI=coord(step);loI=coord(lo+step/2)
def lblog(r):
 z=(r-1)/(r+1);assert 0<=z<Q(1,100)
 return 2*sum(z**(2*j+1)/Q(2*j+1) for j in range(5))
def floor(x):return x.numerator//x.denominator
w=[]
for k in range(nb):
 vals=[]
 for i in range(ns):
  l=lo+(k*ns+i)*step
  vals.append(floor(B*lblog((l+step)/l)))
 w.append(np.array(vals,dtype=np.int64))
assert all(int(t.sum())+2*ns<B for t in w)
from functools import lru_cache
@lru_cache(None)
def con(u):
 if len(u)==1:return w[u[0]],2*ns
 arr,err=con(u[:-1]); other=w[u[-1]]
 assert int(arr.sum())<B and int(other.sum())<B
 out=np.convolve(arr,other)//B
 return out,err+2*ns+len(out)
# aggregate signed contributions in the single common lattice of sums
# half-step lattice accommodates odd/even orders.
# use general D integer coordinate, evaluate with separate sums for each term
# aggregate by order, and sum-start bin index; lo offset depends on order.
G={}; errPos=Q(0);errNeg=Q(0)
for u,Ci in C.items():
 if not u:continue
 arr,err=con(u);k=len(u)
 base=sum(u)*ns;sign=1 if Ci>0 else -1;key=(k,sign)
 if key not in G:G[key]=np.zeros(k*nb*ns,dtype=np.int64)
 assert int(G[key].sum())+abs(Ci)*int(arr.sum())<2**63
 G[key][base:base+len(arr)]+=abs(Ci)*arr
 if Ci>0:errPos+=Q(Ci,10**6)*Q(err,B)
 else:errNeg+=Q(-Ci,10**6)*Q(err,B)
print('rounding errors',float(errPos),float(errNeg),flush=True)
T=10**9
cum={key:np.r_[0,np.cumsum(arr)] for key,arr in G.items()}
assert all(int(arr[-1])+B//1000<2**63 for arr in cum.values())
def ceil(x):return -floor(-x)
Dw=60000;ai=15160;bi=22300;z0=15000
a=Q(379,1500);b=Q(223,600);g=Q(1000000,138159);h=Q(1,2)
assert Q(ai,Dw)==a and Q(bi,Dw)==b
assert D*300000<2**63
def bounds(j):
 lo=np.full_like(j,C[()]*1000,dtype=np.int64);hi=lo.copy()
 for (k,sign),arr in G.items():
  il=np.clip((2*j*D-1-Dw*k*stepI-2*Dw*k*loI)//(2*Dw*stepI)+1,0,len(arr))
  iu=np.clip((2*(j+1)*D+Dw*k*stepI-2*Dw*k*loI)//(2*Dw*stepI)+1,0,len(arr))
  ql=cum[k,sign][il]//(B//1000)
  qu=(cum[k,sign][iu]+(B//1000)-1)//(B//1000)
  if sign>0:lo+=ql;hi+=qu
  else:lo-=qu;hi-=ql
 return np.maximum(0,lo-ceil(T*errNeg)),hi+ceil(T*errPos)
r=np.arange(bi-z0,dtype=np.int64);rlo,rhi=bounds(r)
wlo,whi=bounds(np.arange(ai,bi,dtype=np.int64))
# Universal dual for any selected mass >= A0 with harmonic shape domination:
# E_S Q >= t A0 - ∫ H(w) E[(t-E[Q|Y])_+]dw.
A0=Q(1000,1161); t=140_000_000
loss=Q(0)
for i in range(ai,bi):
 n=i+1-z0;rr=r[:n]
 wu=(T+i-rr-2)//(i-rr-1)
 pl=int((T//(i+1-rr[:-1])).sum())
 assert int(wu.sum())<T//2
 assert int(np.abs(rhi[:n]).max())*int(wu.sum())<2**63
 Ju=(int(rhi[:n]@wu)+T-1)//T
 num=max(0,int(wlo[i-ai])-Ju)
 tl=num*T//(T-pl)
 assert int(np.maximum(0,t-rlo[:n]).max())*int(wu.sum())<2**63
 U=(int(np.maximum(0,t-rlo[:n])@wu)+T-1)//T
 # absence probability <= 1-p_lo; q_no >= tl
 U+=((T-pl)*max(0,t-tl)+T-1)//T
 H=2/(h-Q(i+1,Dw))
 loss+=H*Q(U,T*Dw)
selLo=Q(t,T)*A0-loss
# All tuple sums are strictly <.5, so q(.5) has only mass-rounding error,
# no midpoint cutoff error. Use independent product of rational bin masses.
q0hi=Q(0)
for u,Ci in C.items():
 l=prod(Q(int(w[i].sum()),B) for i in u);up=prod(Q(int(w[i].sum())+2*ns,B) for i in u)
 q0hi+=Q(Ci,10**6)*(up if Ci>=0 else l)
print('global upper',float(q0hi),'selected lower',float(selLo),'gap upper',float(q0hi-selLo))
assert q0hi<selLo
masshi=(q0hi+loss)/Q(t,T)
print('mass upper',float(masshi),'complement lower',float(1-masshi),'loss upper',float(loss))
assert masshi<Q(84304,100000)
assert q0hi-selLo<Q(-25,10000)
# selected-law distance from its conditional mean (for variable W marginal)
lower=[lo+i*dx for i in range(nb)]
mx=0;ct=0
def scan(n,s):
 global mx,ct
 i=len(n)
 if i==nb:
  ct+=1;norm=0
  for v in vs:
   y=v[0]
   for z,u in zip(v[1:],basis[1:]):
    if len(u)==1:t0=n[u[0]]
    elif u[0]==u[1]:t0=n[u[0]]*(n[u[0]]-1)
    else:t0=n[u[0]]*n[u[1]]
    y+=z*t0
   norm+=y*y
  mx=max(mx,norm);return
 for k in range(floor(s/lower[i])+1):scan(n+[k],s-k*lower[i])
scan([],b)
Fmax=Q(mx,10**6)
print('budget',ct,'max norm',float(Fmax),'TV lower',float((selLo-q0hi)/Fmax))
assert (selLo-q0hi)/Fmax>Q(75,10**7)
