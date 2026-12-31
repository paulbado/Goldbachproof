from itertools import combinations_with_replacement,product
from collections import defaultdict
from math import comb,factorial,log,prod
from fractions import Fraction as Q
nb=10;lo=Q(1,50);hi=Q(2499,10000);dx=(hi-lo)/nb
edges=[lo+(i+1)*dx for i in range(nb)]
basis=[()]+[(i,) for i in range(nb)]+[u for u in combinations_with_replacement(range(nb),2) if sum(edges[i] for i in u)<Q(1,4)]
v=[309,98,-70,-199,-297,-344,-331,-230,-50,223,342,-48,-113,-128,-123,-73,14,122,227,-56,-68,-16,65,143,198,0,78,157,201,106,199]
assert len(v)==len(basis)==31
C=defaultdict(int)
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
B=2_000_000_000; ns=1200;step=dx/ns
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
G={};errs=Q(0); Lips=Q(0)
for u,Ci in C.items():
 if not u:continue
 arr,err=con(u);k=len(u)
 base=sum(u)*ns
 if k not in G:G[k]=np.zeros(k*nb*ns,dtype=np.int64)
 assert int(np.abs(G[k]).sum())+abs(Ci)*int(arr.sum())<2**63
 G[k][base:base+len(arr)]+=Ci*arr
 # uniform error from mass rounding + midpoint crossing, bound by density
 lam=[Q(int(w[i].sum())+2*ns,B) for i in range(nb)]
 dens=min(prod(lam[j] for l,j in enumerate(u) if l!=ix)/(lo+i*dx) for ix,i in enumerate(u))
 errs+=Q(abs(Ci),10**6)*(Q(err,B)+dens*k*step)
 Lips+=Q(abs(Ci),10**6)*dens
print('error',float(errs),'Lipschitz',float(Lips),flush=True)
# evaluate approximate q on a common rational midpoint lattice; exact flooring
T=10**9
cum={k:np.r_[0,np.cumsum(arr)] for k,arr in G.items()}
def qscaled(num,den):
 ans=np.full_like(num,C[()]*1000,dtype=np.int64)
 for k,arr in G.items():
  # count nodes STRICTLY below threshold num/den
  idx=np.clip((num*D-1-den*k*loI)//(den*stepI)+1,0,len(arr))
  ans+=cum[k][idx]//(B//1000)
 return ans
assert D*300000<2**63
def ceil(x):return -floor(-x)
Dw=30000; ai=7580; bi=11150; z0=7500
a=Q(379,1500);b=Q(223,600);g=Q(1000000,138159);h=Q(1,2)
assert Q(ai,Dw)==a and Q(bi,Dw)==b
errI=ceil(T*(errs+Lips/Q(2*Dw)))+5
r=np.arange(bi-z0,dtype=np.int64)
rlo=np.maximum(0,qscaled(2*r+1,2*Dw)-errI)
rhi=qscaled(2*r+1,2*Dw)+errI
wlo=qscaled(2*np.arange(ai,bi)+1,2*Dw)-errI
glo=0
for i in range(ai,bi):
 n=i+1-z0; rr=r[:n]
 # upper integration weight, including extra last cell for all w
 wu=(T+i-rr-2)//(i-rr-1)
 # lower p on the guaranteed interval
 pl=int((T//(i+1-rr[:-1])).sum())
 assert int(wu.sum())<T//2
 assert int(np.abs(rhi[:n]).max())*int(wu.sum())<2**63
 Ju=(int(rhi[:n]@wu)+T-1)//T
 num=max(0,int(wlo[i-ai])-Ju)
 tl=num*T//(T-pl)
 assert tl<2**63
 assert int(np.maximum(0,tl-rlo[:n]).max())*int(wu.sum())<2**63
 U=(int(np.maximum(0,tl-rlo[:n])@wu)+T-1)//T
 cap=2/(g*(h-Q(i+1,Dw)))
 L=tl-ceil(cap*U)
 glo+=L
selLo=g*Q(glo,T*Dw)
q0hi=Q(int(qscaled(np.array([1],dtype=np.int64),2)[0]),T)+errs+Q(5,T)
print('global upper',float(q0hi),'selected lower',float(selLo),'gap upper',float(q0hi-selLo),flush=True)
assert q0hi-selLo<Q(-1,1000)
# exact upper on F² on every selected row using lower-endpoint mass budget
# (strict inequalities ignored conservatively)
lower=[lo+i*dx for i in range(nb)]
mx=0;mn=0;ct=0
def scan(n,s):
 global mx,mn,ct
 i=len(n)
 if i==nb:
  ct+=1
  y=v[0]
  for z,u in zip(v[1:],basis[1:]):
   if len(u)==1:t=n[u[0]]
   elif u[0]==u[1]:t=n[u[0]]*(n[u[0]]-1)
   else:t=n[u[0]]*n[u[1]]
   y+=z*t
  mx=max(mx,y);mn=min(mn,y);return
 for k in range(floor(s/lower[i])+1):scan(n+[k],s-k*lower[i])
scan([],b)
print('budget patterns',ct,'F range',mn,mx)
Fmax=Q(max(mx*mx,mn*mn),10**6)
print('TV lower',float((selLo-q0hi)/Fmax))
assert q0hi-selLo<Q(-7,1000)
assert (selLo-q0hi)/Fmax>Q(4,100000)
