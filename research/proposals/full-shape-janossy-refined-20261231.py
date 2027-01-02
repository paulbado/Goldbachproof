# Exact verifier, no floating optimization used.
from fractions import Fraction as Q
from math import comb,factorial,prod
from itertools import product
from functools import lru_cache
import numpy as np
dual = [[['BV', [0, 0, 0, 0, 1, 0, 0, 0, 0, 0]], 10000000000000000], [['BV', [0, 0, 0, 1, 0, 0, 0, 0, 0, 0]], 10000000000000002], [['BV', [0, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 6546656254201638], [['BV', [0, 0, 1, 1, 0, 0, 0, 0, 0, 0]], -7860278919776729], [['BV', [0, 0, 2, 0, 0, 0, 0, 0, 0, 0]], -1546656254201638], [['BV', [0, 1, 0, 0, 1, 0, 0, 0, 0, 0]], -7653682956749936], [['BV', [0, 1, 0, 1, 0, 0, 0, 0, 0, 0]], -7139721080218719], [['BV', [0, 1, 1, 0, 0, 0, 0, 0, 0, 0]], 3453343745798362], [['BV', [0, 2, 0, 0, 0, 0, 0, 0, 0, 0]], 5000000000000000], [['BV', [1, 0, 0, 0, 1, 0, 0, 0, 0, 0]], -6088235406334203], [['BV', [1, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 3453343745798360], [['BV', [1, 1, 0, 0, 0, 0, 0, 0, 0, 0]], 7415419562151806], [['BV', [0, 3, 0, 0, 0, 0, 0, 0, 0, 0]], -2010055343208623], [['BV', [1, 1, 1, 0, 0, 0, 0, 0, 0, 0]], -9759288343137288], [['BV', [1, 2, 0, 0, 0, 0, 0, 0, 0, 0]], -7415419562151806], [['BV', [2, 0, 0, 1, 0, 0, 0, 0, 0, 0]], -4137946785951262], [['BV', [2, 0, 1, 0, 0, 0, 0, 0, 0, 0]], -1726671872899180], [['BV', [2, 1, 0, 0, 0, 0, 0, 0, 0, 0]], -2415419562151807], [['BV', [3, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 1666666666666667], [['BV', [3, 1, 0, 0, 0, 0, 0, 0, 0, 0]], -1292290218924096], [['BV', [4, 0, 0, 0, 0, 0, 0, 0, 0, 0]], -1250000000000000], [['BTref', [0, 0, 0, 2, 0, 0, 0, 0, 0, 0]], 273994461783968], [['partialBV', [0, 0, 1, 0, 1, 0, 0, 0, 0, 0]], 2694109422051166], [['BTref', [0, 1, 2, 0, 0, 0, 0, 0, 0, 0]], 1072936027659878], [['BTref', [0, 2, 0, 1, 0, 0, 0, 0, 0, 0]], 1127264562400281], [['BTref', [0, 2, 1, 0, 0, 0, 0, 0, 0, 0]], 1581183736849347], [['BTref', [1, 0, 1, 1, 0, 0, 0, 0, 0, 0]], 1728465281249578], [['partialBV', [1, 0, 2, 0, 0, 0, 0, 0, 0, 0]], 324426450874714], [['BTref', [1, 1, 0, 0, 1, 0, 0, 0, 0, 0]], 3115088217386555], [['BTref', [1, 1, 0, 1, 0, 0, 0, 0, 0, 0]], 2193676369099478], [['BTref', [2, 0, 0, 0, 1, 0, 0, 0, 0, 0]], 1088235406334202], [['BTref', [0, 0, 2, 2, 0, 0, 0, 0, 0, 0]], 817670192818954], [['BTref', [0, 0, 3, 0, 1, 0, 0, 0, 0, 0]], 32351570341854], [['BTref', [0, 0, 3, 1, 0, 0, 0, 0, 0, 0]], 536800920322516], [['BTref', [0, 0, 4, 0, 0, 0, 0, 0, 0, 0]], 38797651040814], [['BTref', [0, 1, 1, 0, 2, 0, 0, 0, 0, 0]], 185076117721564], [['BTref', [0, 1, 1, 1, 1, 0, 0, 0, 0, 0]], 686768449894690], [['BTref', [0, 1, 1, 2, 0, 0, 0, 0, 0, 0]], 559338871547848], [['BTref', [0, 1, 2, 1, 0, 0, 0, 0, 0, 0]], 226700278215769], [['BTref', [0, 2, 0, 0, 2, 0, 0, 0, 0, 0]], 641606241295057], [['BTref', [0, 2, 0, 1, 1, 0, 0, 0, 0, 0]], 180946069212476], [['BTref', [0, 2, 0, 2, 0, 0, 0, 0, 0, 0]], 25643863956448], [['BTref', [0, 3, 0, 0, 1, 0, 0, 0, 0, 0]], 334124121480765], [['BTref', [0, 4, 0, 0, 0, 0, 0, 0, 0, 0]], 197971956213384], [['BTref', [1, 0, 0, 1, 2, 0, 0, 0, 0, 0]], 45533772803733], [['BTref', [1, 0, 0, 2, 1, 0, 0, 0, 0, 0]], 2287570477690], [['BTref', [1, 0, 1, 0, 2, 0, 0, 0, 0, 0]], 222650185245810], [['BTref', [1, 3, 0, 0, 0, 0, 0, 0, 0, 0]], 2000977606874321], [['BTref', [2, 0, 0, 0, 2, 0, 0, 0, 0, 0]], -104], [['BTref', [2, 1, 1, 0, 0, 0, 0, 0, 0, 0]], 4102566782036572], [['BTref', [2, 2, 0, 0, 0, 0, 0, 0, 0, 0]], 2389376236908566], [['BTref', [3, 0, 0, 1, 0, 0, 0, 0, 0, 0]], 1879209102009142], [['partialBV', [3, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 228106144012097], [['BTref', [0, 3, 0, 2, 0, 0, 0, 0, 0, 0]], 32199685567219], [['BTref', [0, 4, 0, 0, 1, 0, 0, 0, 0, 0]], 42230444515126], [['BTref', [1, 1, 2, 0, 1, 0, 0, 0, 0, 0]], 249853767241721], [['BTref', [1, 1, 2, 1, 0, 0, 0, 0, 0, 0]], 404264906625705], [['BTref', [1, 2, 1, 0, 1, 0, 0, 0, 0, 0]], 354140132162059], [['BTref', [1, 2, 1, 1, 0, 0, 0, 0, 0, 0]], 188873442535733], [['BTref', [1, 3, 0, 0, 0, 1, 0, 0, 0, 0]], 27], [['BTref', [2, 0, 0, 3, 0, 0, 0, 0, 0, 0]], 43180216912577], [['BTref', [2, 0, 1, 1, 1, 0, 0, 0, 0, 0]], 112546598748603], [['BTref', [2, 0, 1, 2, 0, 0, 0, 0, 0, 0]], 79090833767575], [['BTref', [2, 0, 2, 0, 1, 0, 0, 0, 0, 0]], 125422051940170], [['partialBV', [2, 3, 0, 0, 0, 0, 0, 0, 0, 0]], 458257146512860], [['BTref', [3, 0, 0, 0, 2, 0, 0, 0, 0, 0]], 2287570477795], [['partialBV', [3, 1, 1, 0, 0, 0, 0, 0, 0, 0]], 502108860901254], [['partialBV', [4, 0, 0, 1, 0, 0, 0, 0, 0, 0]], 266305466322928], [['BTref', [4, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 214808412021275], [['BTref', [4, 1, 0, 0, 0, 0, 0, 0, 0, 0]], 888645214879050], [['BTref', [5, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 416666666666684], [['BTref', [0, 6, 0, 0, 0, 0, 0, 0, 0, 0]], 27689912428079], [['BTref', [3, 0, 2, 1, 0, 0, 0, 0, 0, 0]], 2862320719511], [['BTref', [3, 0, 3, 0, 0, 0, 0, 0, 0, 0]], 49290266650130], [['BTref', [4, 0, 2, 0, 0, 0, 0, 0, 0, 0]], 14985084846147], [['BTref', [5, 0, 0, 0, 0, 1, 0, 0, 0, 0]], -4], [['partialBV', [5, 1, 0, 0, 0, 0, 0, 0, 0, 0]], 148905993481367], [['partialBV', [6, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 69444444444449], [['partialBV', [6, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 926459290625], [['BTref', [7, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 1422974621144], [['BTref', [7, 0, 0, 1, 0, 0, 0, 0, 0, 0]], 935117687518], [['BTref', [8, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 2049247601079], [['BTref', [8, 1, 0, 0, 0, 0, 0, 0, 0, 0]], 443302771322]]
K=Q(5,3);h=Q(1,2);a=Q(379,1500);b=Q(223,600)
edges=[Q(s) for s in ['.05','.10','.15','.20','.25','.30','.374','.40','.45','.49','.50']]
nb=len(edges)-1;den=10**16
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
p0=next((v for key,v in dual if key=='mass'),0);mu=next((v for key,v in dual if key=='Whi'),0)
terms=[(key[0],tuple(key[1]),v if key[0]=='BV' else max(0,v)) for key,v in dual if isinstance(key,list)]
assert mu>=0 and all(kind in ['BV','BTref','partialBV'] for kind,n,v in terms) and all(v>=0 for kind,n,v in terms if kind!='BV')
assert all(not isinstance(key,str) or key in ['mass','Whi'] for key,v in dual)
def poly(n):return p0+sum(v*f(n,m)*(1 if kind!='partialBV' else -1) for kind,m,v in terms)
eta=max(Q(0),max((Q(mu)*K-poly(n))/den for n in C))
print('uniform correction eta',float(eta),flush=True)
# Bound E D using strict BV and BT bounds. Exact low logarithm mass E W=h.
lams=[logbd(y/x) for x,y in zip(edges,edges[1:])]
target=Q(p0,den)-Q(mu,den)*h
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
for kind,n,v in terms:
 right=sum(k*x for k,x in zip(n,edges[1:]))
 if kind=='BV':
  assert right<h
  val=prod(lams[i][v>=0]**k for i,k in enumerate(n))
 elif kind=='partialBV':
  u=tuple(i for i,j in enumerate(n) for _ in range(j))
  z,err=con(u);k=len(u);start=sum(E[i] for i in u)
  stop=max(0,min(len(z),D//2-start-k))
  val=-Q(int(z[:stop].sum()),B)
 else:
  assert kind=='BTref' and right<1
  u=tuple(i for i,j in enumerate(n) for _ in range(j))
  z,err=con(u);k=len(u);start=sum(E[i] for i in u)
  smax=start+k+np.arange(len(z),dtype=np.int64)
  assert int(smax[-1])<D
  wt=np.where(smax<D//2,T,(2*T*D+(D-smax)-1)//(D-smax))
  val=Q(sum(int(x)*int(y) for x,y in zip(z,wt)),B*T)+Q(err,B)*2/(1-right)
 target+=Q(v,den)*val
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
assert bound<Q(1000,1161)
