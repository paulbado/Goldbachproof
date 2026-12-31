# Exact verifier, no floating optimization used.
from fractions import Fraction as Q
from math import comb,factorial,prod
from itertools import product
from functools import lru_cache
import numpy as np
dual = [[['BV', [0, 0, 0, 0, 1, 0, 0, 0, 0, 0]], 13465666666666666], [['BV', [0, 0, 0, 1, 0, 0, 0, 0, 0, 0]], 13830600000000000], [['BV', [0, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 8617225769531172], [['BV', [0, 0, 1, 1, 0, 0, 0, 0, 0, 0]], -10504698512568830], [['BV', [0, 0, 2, 0, 0, 0, 0, 0, 0, 0]], -2106525769531172], [['BV', [0, 1, 0, 0, 1, 0, 0, 0, 0, 0]], -10312723787692484], [['BV', [0, 1, 0, 1, 0, 0, 0, 0, 0, 0]], -9934673146096558], [['BV', [0, 1, 1, 0, 0, 0, 0, 0, 0, 0]], 4634240897135494], [['BV', [0, 2, 0, 0, 0, 0, 0, 0, 0, 0]], 6812166666666667], [['BV', [1, 0, 0, 0, 1, 0, 0, 0, 0, 0]], -8220203703703712], [['BV', [1, 0, 0, 1, 0, 0, 0, 0, 0, 0]], -610866666666665], [['BV', [1, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 4999174230468827], [['BV', [1, 1, 0, 0, 0, 0, 0, 0, 0, 0]], 9939537170382770], [['BV', [0, 3, 0, 0, 0, 0, 0, 0, 0, 0]], -2810813697926794], [['BV', [1, 1, 1, 0, 0, 0, 0, 0, 0, 0]], -13464371749134810], [['BV', [1, 2, 0, 0, 0, 0, 0, 0, 0, 0]], -10054570503716102], [['BV', [2, 0, 0, 1, 0, 0, 0, 0, 0, 0]], -5171043623260426], [['BV', [2, 0, 1, 0, 0, 0, 0, 0, 0, 0]], -2729653781901079], [['BV', [2, 1, 0, 0, 0, 0, 0, 0, 0, 0]], -3155137170382770], [['BV', [3, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 2270722222222223], [['BV', [3, 1, 0, 0, 0, 0, 0, 0, 0, 0]], -1896609192586393], [['BV', [4, 0, 0, 0, 0, 0, 0, 0, 0, 0]], -1702711111111111], [['BTref', [0, 0, 0, 2, 0, 0, 0, 0, 0, 0]], 407678193225089], [['partialBV', [0, 0, 1, 0, 1, 0, 0, 0, 0, 0]], 3732419988530518], [['BTref', [0, 1, 2, 0, 0, 0, 0, 0, 0, 0]], 1510904468008703], [['BTref', [0, 2, 0, 1, 0, 0, 0, 0, 0, 0]], 1627132369343303], [['BTref', [0, 2, 1, 0, 0, 0, 0, 0, 0, 0]], 2321926874799899], [['BTref', [1, 0, 1, 1, 0, 0, 0, 0, 0, 0]], 2435239878976657], [['partialBV', [1, 0, 2, 0, 0, 0, 0, 0, 0, 0]], 411089986997201], [['BTref', [1, 1, 0, 0, 1, 0, 0, 0, 0, 0]], 4330887974794986], [['BTref', [1, 1, 0, 1, 0, 0, 0, 0, 0, 0]], 3142517892314296], [['BTref', [2, 0, 0, 0, 1, 0, 0, 0, 0, 0]], 1487370370370374], [['BTref', [0, 0, 2, 1, 1, 0, 0, 0, 0, 0]], 2149185385575], [['BTref', [0, 0, 2, 2, 0, 0, 0, 0, 0, 0]], 1033097192079667], [['BTref', [0, 0, 3, 0, 1, 0, 0, 0, 0, 0]], 59925960951176], [['BTref', [0, 0, 3, 1, 0, 0, 0, 0, 0, 0]], 745162141050027], [['BTref', [0, 0, 4, 0, 0, 0, 0, 0, 0, 0]], 46404534221873], [['BTref', [0, 1, 0, 3, 0, 0, 0, 0, 0, 0]], 2826945777991], [['BTref', [0, 1, 1, 0, 2, 0, 0, 0, 0, 0]], 303990853707996], [['BTref', [0, 1, 1, 1, 1, 0, 0, 0, 0, 0]], 891583675300828], [['BTref', [0, 1, 1, 2, 0, 0, 0, 0, 0, 0]], 685302912551840], [['BTref', [0, 1, 2, 1, 0, 0, 0, 0, 0, 0]], 490814615636263], [['BTref', [0, 2, 0, 0, 2, 0, 0, 0, 0, 0]], 824523103867617], [['BTref', [0, 2, 0, 1, 1, 0, 0, 0, 0, 0]], 265136678926740], [['BTref', [0, 2, 0, 2, 0, 0, 0, 0, 0, 0]], 7412339445418], [['BTref', [0, 3, 0, 0, 1, 0, 0, 0, 0, 0]], 467627871553026], [['BTref', [0, 4, 0, 0, 0, 0, 0, 0, 0, 0]], 297546724049092], [['BTref', [1, 0, 0, 1, 2, 0, 0, 0, 0, 0]], 63075617283951], [['BTref', [1, 0, 1, 0, 2, 0, 0, 0, 0, 0]], 304854281501071], [['BTref', [1, 3, 0, 0, 0, 0, 0, 0, 0, 0]], 2732495157520082], [['BTref', [2, 1, 1, 0, 0, 0, 0, 0, 0, 0]], 5745932834132057], [['BTref', [2, 2, 0, 0, 0, 0, 0, 0, 0, 0]], 3111503837049437], [['BTref', [3, 0, 0, 1, 0, 0, 0, 0, 0, 0]], 2346523183648834], [['partialBV', [3, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 124484084526082], [['BTref', [0, 3, 0, 2, 0, 0, 0, 0, 0, 0]], 48728797146451], [['BTref', [0, 4, 0, 0, 1, 0, 0, 0, 0, 0]], 56168013624979], [['BTref', [1, 1, 2, 0, 1, 0, 0, 0, 0, 0]], 305830101801475], [['BTref', [1, 1, 2, 1, 0, 0, 0, 0, 0, 0]], 476361223431482], [['BTref', [1, 2, 1, 0, 1, 0, 0, 0, 0, 0]], 445808549288165], [['BTref', [1, 2, 1, 1, 0, 0, 0, 0, 0, 0]], 213369208829301], [['BTref', [2, 0, 0, 3, 0, 0, 0, 0, 0, 0]], 60640243157169], [['BTref', [2, 0, 1, 1, 1, 0, 0, 0, 0, 0]], 156050012668175], [['BTref', [2, 0, 1, 2, 0, 0, 0, 0, 0, 0]], 86803588792840], [['BTref', [2, 0, 2, 0, 1, 0, 0, 0, 0, 0]], 172283443105395], [['partialBV', [2, 3, 0, 0, 0, 0, 0, 0, 0, 0]], 562959104782783], [['partialBV', [3, 1, 1, 0, 0, 0, 0, 0, 0, 0]], 709378982618049], [['BTref', [3, 2, 0, 0, 0, 0, 0, 0, 0, 0]], 108135964559897], [['partialBV', [4, 0, 0, 1, 0, 0, 0, 0, 0, 0]], 330122007048961], [['BTref', [4, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 250578235172385], [['BTref', [4, 1, 0, 0, 0, 0, 0, 0, 0, 0]], 1261616283582052], [['BTref', [5, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 567350000000000], [['BTref', [0, 6, 0, 0, 0, 0, 0, 0, 0, 0]], 35855309852142], [['BTref', [3, 0, 2, 1, 0, 0, 0, 0, 0, 0]], 638930910288], [['BTref', [3, 0, 3, 0, 0, 0, 0, 0, 0, 0]], 63681273196443], [['BTref', [4, 0, 2, 0, 0, 0, 0, 0, 0, 0]], 21180093929519], [['partialBV', [5, 1, 0, 0, 0, 0, 0, 0, 0, 0]], 201602874324341], [['partialBV', [6, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 94448148148148], [['BTref', [7, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 1538930429702], [['BTref', [7, 0, 0, 1, 0, 0, 0, 0, 0, 0]], 1160911665976], [['BTref', [8, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 3150421422150], [['BTref', [8, 1, 0, 0, 0, 0, 0, 0, 0, 0]], 117699598200]]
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
nw=15;sub=600;fine=nw*sub;delta=(b-a)/fine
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
# Weighted loss directly in the finite Newton basis; aggregate coefficients first.
assert mu==0
scale=lcm(den,eta.denominator,K.denominator,a.denominator,delta.denominator)
gg=[int((Q(poly(n),den)+eta)*scale) for n in S]
K0=int((K-a)*scale);step0=int(delta*scale)
assert Q(K0,scale)==K-a and Q(step0,scale)==delta
subsets=[]
ptr={n:j for j,n in enumerate(S)}
for m in S:
 subsets.append([(ptr[n],(-1)**(sum(m)-sum(n))*prod(comb(y,x) for x,y in zip(n,m))) for n in product(*[range(k+1) for k in m])])
acc=0
for j in range(fine):
 w0=K0-j*step0
 dd=[max(0,w0-g) for g in gg]
 z=0
 for i,m in enumerate(S):
  c=sum(dd[t]*c for t,c in subsets[i])
  z+=c*int(upper[i][j] if c>=0 else lower[i][j])
 assert z>=0
 wt=ce(T*2*delta/(h-a-(j+1)*delta))
 acc+=z*wt
loss=Q(acc,scale*T*T)
print('E D upper',float(target),'loss upper',float(loss),flush=True)
bound=eta+target+loss
print('verified WEIGHTED I mass upper',float(bound),flush=True)
assert bound<Q(116546,100000)
assert K-h-bound>Q(12,10000)
# Uniform endpoint interval: pattern sets stay unchanged (all lower edges multiples of 1/500).
dK=Q(1,20000)
assert K+dK<Q(834,500) and b+dK<Q(186,500)
extra=2*dK*(b-a)/(h-b)+2*dK*(K+dK-b)/(h-b-dK)
assert Q(116546,100000)+extra<K-h-Q(1,10000)
print('uniform extension extra',float(extra),'uniform gap at least .0001',flush=True)
