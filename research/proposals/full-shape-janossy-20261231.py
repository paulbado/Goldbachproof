# Exact verifier, no floating optimization used.
from fractions import Fraction as Q
from math import comb,factorial,prod
from itertools import product
from functools import lru_cache
import numpy as np
dual = [['mass', 118205449693657], [['BV', [0, 0, 0, 0, 1, 0, 0, 0, 0, 0]], 4215760004236], [['BV', [0, 0, 0, 1, 0, 0, 0, 0, 0, 0]], 3577812761009], [['BV', [0, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 1402470301527], [['BV', [0, 0, 1, 1, 0, 0, 0, 0, 0, 0]], -2228937467532], [['BV', [0, 0, 2, 0, 0, 0, 0, 0, 0, 0]], -333499622370], [['BV', [0, 1, 0, 0, 1, 0, 0, 0, 0, 0]], -2650816227015], [['BV', [0, 1, 0, 1, 0, 0, 0, 0, 0, 0]], -2683922590905], [['BV', [0, 1, 1, 0, 0, 0, 0, 0, 0, 0]], 2813289702709], [['BV', [0, 2, 0, 0, 0, 0, 0, 0, 0, 0]], 1826551031847], [['BV', [1, 0, 0, 0, 1, 0, 0, 0, 0, 0]], -1766805882197], [['BV', [1, 0, 0, 1, 0, 0, 0, 0, 0, 0]], 637947243227], [['BV', [1, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 2052443006513], [['BV', [1, 1, 0, 0, 0, 0, 0, 0, 0, 0]], 1402470301527], [['BV', [0, 3, 0, 0, 0, 0, 0, 0, 0, 0]], -393522386343], [['BV', [1, 1, 1, 0, 0, 0, 0, 0, 0, 0]], -2657875059611], [['BV', [1, 2, 0, 0, 0, 0, 0, 0, 0, 0]], -379821419861], [['BV', [2, 0, 0, 1, 0, 0, 0, 0, 0, 0]], -731613552726], [['BV', [2, 0, 1, 0, 0, 0, 0, 0, 0, 0]], -364469184887], [['BV', [2, 1, 0, 0, 0, 0, 0, 0, 0, 0]], 424080730320], [['BV', [3, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 271164410589], [['BV', [3, 1, 0, 0, 0, 0, 0, 0, 0, 0]], -169781620200], [['BV', [4, 0, 0, 0, 0, 0, 0, 0, 0, 0]], -25175501178], [['BT', [0, 0, 2, 2, 0, 0, 0, 0, 0, 0]], 183867764197], [['BT', [0, 0, 3, 1, 0, 0, 0, 0, 0, 0]], 150431078538], [['BT', [0, 0, 4, 0, 0, 0, 0, 0, 0, 0]], 4987728606], [['BT', [0, 1, 0, 3, 0, 0, 0, 0, 0, 0]], 18182913002], [['BT', [0, 1, 1, 2, 0, 0, 0, 0, 0, 0]], 68425085139], [['BT', [0, 2, 0, 0, 2, 0, 0, 0, 0, 0]], 95755174358], [['BT', [0, 2, 0, 1, 1, 0, 0, 0, 0, 0]], 215635548709], [['BT', [0, 2, 0, 2, 0, 0, 0, 0, 0, 0]], 124900020224], [['BT', [1, 1, 0, 0, 2, 0, 0, 0, 0, 0]], 142547756388], [['BT', [1, 1, 0, 1, 1, 0, 0, 0, 0, 0]], 75444691340], [['BT', [2, 0, 0, 0, 2, 0, 0, 0, 0, 0]], 45194068432], [['BT', [0, 4, 0, 0, 1, 0, 0, 0, 0, 0]], 8629366295], [['BT', [0, 5, 0, 0, 0, 0, 0, 0, 0, 0]], 14732684348], [['BT', [1, 2, 1, 0, 1, 0, 0, 0, 0, 0]], 61785279795], [['BT', [1, 2, 1, 1, 0, 0, 0, 0, 0, 0]], 40998296981], [['BT', [2, 1, 0, 1, 1, 0, 0, 0, 0, 0]], 26723052619], [['BT', [2, 1, 1, 0, 1, 0, 0, 0, 0, 0]], 92642350882], [['BT', [2, 1, 1, 1, 0, 0, 0, 0, 0, 0]], 213370091507], [['BT', [3, 0, 0, 1, 1, 0, 0, 0, 0, 0]], 28422843327], [['BT', [3, 0, 0, 2, 0, 0, 0, 0, 0, 0]], 31154383436], [['BT', [1, 5, 0, 0, 0, 0, 0, 0, 0, 0]], 1499990738], [['BT', [2, 2, 2, 0, 0, 0, 0, 0, 0, 0]], 50284680873], [['BT', [2, 3, 1, 0, 0, 0, 0, 0, 0, 0]], 485985555], [['BT', [2, 4, 0, 0, 0, 0, 0, 0, 0, 0]], 3516409597], [['BT', [3, 1, 2, 0, 0, 0, 0, 0, 0, 0]], 15498850032], [['BT', [3, 2, 1, 0, 0, 0, 0, 0, 0, 0]], 11967465736], [['BT', [4, 0, 0, 2, 0, 0, 0, 0, 0, 0]], 3074154595], [['BT', [4, 1, 0, 1, 0, 0, 0, 0, 0, 0]], 1201614710], [['BT', [3, 4, 0, 0, 0, 0, 0, 0, 0, 0]], 515735746], [['BT', [4, 3, 0, 0, 0, 0, 0, 0, 0, 0]], 1202628557], [['BT', [5, 1, 0, 1, 0, 0, 0, 0, 0, 0]], 396524410], [['BT', [5, 1, 1, 0, 0, 0, 0, 0, 0, 0]], 852923381], [['BT', [5, 2, 0, 0, 0, 0, 0, 0, 0, 0]], 1465095448], [['BT', [6, 0, 0, 1, 0, 0, 0, 0, 0, 0]], 22682467], [['BT', [6, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 70828434], [['BT', [6, 1, 0, 0, 0, 0, 0, 0, 0, 0]], 359763563], [['BT', [9, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 157749], ['Whi', 70923269816194]]
K=Q(5,3);h=Q(1,2);a=Q(379,1500);b=Q(223,600)
edges=[Q(s) for s in ['.05','.10','.15','.20','.25','.30','.374','.40','.45','.49','.50']]
nb=len(edges)-1;den=10**14
def pats(m):
 out=[]
 def rec(n,s):
  i=len(n)
  if i==nb:out.append(tuple(n));return
  for k in range(int(s//edges[i])+1):rec(n+(k,),s-k*edges[i])
 rec(tuple(),m);out.sort(key=sum);return out
S=pats(b);C=pats(K);assert len(S)==44 and len(C)==34055
def logbd(r,k=25):
 assert r>=1
 z=(r-1)/(r+1)
 val=2*sum(z**(2*j+1)/Q(2*j+1) for j in range(k))
 return val,val+2*z**(2*k+1)/((2*k+1)*(1-z*z))
def fl(x):return x.numerator//x.denominator
def ce(x):return -fl(-x)
def f(n,m):
 return prod(prod(range(nj-mj+1,nj+1)) if mj<=nj else 0 for nj,mj in zip(n,m))
# D(N,W)=P(N)-mu W. Reconstruct the exact rounded dual polynomial.
p0=next(v for key,v in dual if key=='mass');mu=next(v for key,v in dual if key=='Whi')
terms=[(key[0],tuple(key[1]),v) for key,v in dual if isinstance(key,list)]
assert mu>=0 and all(v>=0 for kind,n,v in terms if kind=='BT')
def poly(n):return p0+sum(v*f(n,m) for kind,m,v in terms)
eta=max(Q(0),max((Q(mu)*K-poly(n))/den for n in C))
print('uniform correction eta',float(eta),flush=True)
# Bound E D using strict BV and BT bounds. Exact low logarithm mass E W=h.
lams=[logbd(y/x) for x,y in zip(edges,edges[1:])]
target=Q(p0,den)-Q(mu,den)*h
for kind,n,v in terms:
 right=sum(k*x for k,x in zip(n,edges[1:]))
 assert right<(h if kind=='BV' else 1)
 val=prod(lams[i][v>=0]**k for i,k in enumerate(n))
 if kind=='BT':val*=2/(1-right)
 target+=Q(v,den)*val
# Janossy cap: finite factorial inversion. Exact rational cell masses rounded down.
# On mesh D, each coordinate is rounded to the midpoint; tuple sum differs by <=k/(2D).
D=20000;B=10**9;T=10**9
E=[int(x*D) for x in edges]; assert all(Q(x,D)==y for x,y in zip(E,edges))
ww=[]
for l,r in zip(E,E[1:]):
 arr=[];err=0
 for x in range(l,r):
  z0,z1=logbd(Q(x+1,x),5);lo=fl(B*z0);hi=ce(B*z1);arr.append(lo);err+=hi-lo
 vals=np.array(arr,dtype=np.int64);assert int(vals.sum())+err<B
 ww.append((vals,err))
@lru_cache(None)
def con(u):
 if len(u)==1:return ww[u[0]]
 z,e=con(u[:-1]);w,ew=ww[u[-1]]
 assert int(z.sum())+e<B and int(w.sum())+ew<B
 # Every convolution entry nonnegative, total <B^2<2^63.
 out=np.convolve(z,w)//B
 return out,e+ew+len(out)
# Fine W mesh nested in 15 outer bands; choose 300 subcells per outer band.
nw=15;sub=300;fine=nw*sub;delta=(b-a)/fine
# use common rational lattice for floor/ceil threshold comparisons
from math import lcm
L=lcm(a.denominator,delta.denominator,2*D);step=Q(1,D)*L;assert step.denominator==1
step=int(step);ali=int(a*L);dli=int(delta*L)
wl=ali+np.arange(fine,dtype=np.int64)*dli;wu=wl+dli
lower=[];upper=[]
for n in S:
 k=sum(n);fac=prod(factorial(j) for j in n)
 if not k:
  lower.append(np.full(fine,T,dtype=np.int64));upper.append(np.full(fine,T,dtype=np.int64));continue
 u=tuple(i for i,j in enumerate(n) for _ in range(j));z,err=con(u)
 start=sum(E[i] for i in u)*step+k*step//2;assert step%2==0
 cumul=np.r_[0,np.cumsum(z)]
 # guarantee sum < w for all coordinate choices, and include all possible contributing cells
 il=np.clip((wl-start-k*step//2-1)//step+1,0,len(z))
 iu=np.clip((wu-start+k*step//2)//step+1,0,len(z))
 assert B==T
 lower.append(cumul[il]//fac)
 upper.append((cumul[iu]+err+fac-1)//fac)
# P(N=n)=sum_{m>=n} (-1)^(|m|-|n|) binom(m,n) E binom(N,m).
# Keep signed interval directions. The upper bounds lie in [0,1] after clipping.
loss=Q(0);cap_total=0
for i,n in enumerate(S):
 Pu=np.zeros(fine,dtype=np.int64)
 for j,m in enumerate(S):
  if any(x>y for x,y in zip(n,m)):continue
  c=prod(comb(y,x) for x,y in zip(n,m))
  Pu+=c*upper[j] if (sum(m)-sum(n))%2==0 else -c*lower[j]
 assert min(Pu)>=0 # the true probability is nonnegative, so upper cannot be negative
 Pu=np.minimum(T,Pu)
 # exact integral bound on each outer band: fine subcell sup for shape prob, H at its right end.
 for cell in range(nw):
  high=a+(cell+1)*(b-a)/nw
  deficit=max(Q(0),1-Q(poly(n),den)+Q(mu,den)*high-eta)
  if not deficit:continue
  # use rational upper rounded H*delta weight with scale T.
  s=0
  for j in range(cell*sub,(cell+1)*sub):
   if sum(x*y for x,y in zip(n,edges[:-1]))>=a+(j+1)*delta:continue
   wt=ce(T*2*delta/(h-a-(j+1)*delta))
   s+=int(Pu[j])*wt
  cap=Q(s,T*T)
  loss+=deficit*cap
print('E D upper',float(target),'loss upper',float(loss),flush=True)
bound=eta+target+loss
print('verified S mass upper',float(bound),flush=True)
assert bound<Q(881,1000)
