from math import *
from fractions import Fraction as Fr
from scipy.integrate import quad
from scipy.optimize import brentq
# ---- #76 pair thresholds
K=5/3;a=2/3;c=.8427;b=K-c
print("D0",2/log(1.5))
F=lambda t:12/(13/3-3*t)
M=lambda D:quad(lambda t:min(F(t)-1,D/2)/t,a,b,limit=200)[0]
D1=brentq(lambda D:M(D)-1,5,20,xtol=1e-12); print("D1",D1,"M(12)",M(12),"log(4/3)",log(4/3))
# ---- #75 row inequality a+z-1 <= 27/25 z a on 1<=a<=2z, a+z<=5/3
worst=0
for i in range(1,3001):
  z=i/3000
  for j in range(0,301):
    aa=1+j/300*(min(2*z,5/3-z)-1)
    if aa<1 or aa>min(2*z,5/3-z): continue
    worst=max(worst,(aa+z-1)/(z*aa))
print("triple ratio max",worst,27/25,"area",Fr(1,6)/(Fr(27,25)*12),Fr(25,1944))
# ---- #74 table (A)
def A(t,u,m,s,v=2/3):
  be=5/3-t-u
  return max(-.0015,(v-t-2*s)/2,(v/2-t+max(0,v-m*be)+(2*m-2)*s)/2)
for row in [(.55,.90,3,19/360),(.56,.88,3,1/18),(.55,.82,2,.065)]:
  print("A",row,A(*row),A(*row,v=2/3+.0001))
# ---- #77 constants
a7=.6671;b7=.99998
c1=.5+2*log(.5/(1-a7)); c2=max(8*(1/(1+b7-k)-1/(2-k)) for k in (5/3,1.667))
for k in (5/3,1.667):
  rem=k-c1-8*(1/(1+b7-k)-1/(2-k))-.001667-1.04*(b7-a7)
  print("prime-grid K",k,"c1",c1,"remaining",rem)
# ---- #78 HBP Th1.6 r=14 saving, #79 Th1.7 r=56, Th1.2 r=500
print("78 saving",.33/14-9/(4*14*8),"net vs Fourier loss",.33/14-9/(4*14*8)-.00001-.00155)
print("79 endpoint",.29/56-29/(4*56*28)-.00001)
print("79 C Th1.2",.275/500-522/(4*500**2),"C refined Th1.7",.286/56-29/(4*56*28)-.00001)
h=1/3;print("79 factorial exponent",5*(h+.005)/(6000*h),"vs 2s",2*.00053)
print("79 C lower mean",log(2)*log(1332/1322)/116,1/25000,"greedy",1-8e-9*log(26000))
print("79 C W exp",5/3-1.332-.006,"Taylor err",.322-7*(5/3-1.332-.006-.275),"refined",.322-8*(5/3-1.332-.006-.286))
print("78 C_P",log(35/32),"joint coeff",log(35/32)*(log(35/32)**2-.02*log(35/32)-.002))
# ---- #72 independent recomputation of a few cells
from math import log as ln
def cellT0(a0,b,C,U):
  c=1e-7;f0=b-1+c;T=0.5/U;n=int(round(2000*U))
  for j in range(1,n+1):
    uj=j/2000;w0=1-C*uj-c;best=0
    for k in range(4,56):
      r=.4999*min(w0/(k*(k-1)+1),(k*w0-f0)/k**2)
      best=max(best,r)
    T*=(uj+best)/(uj-1/2000+best)
  return .50001+2*ln(T)
for (a0,b,C,U) in [(9.80,9.81,2,.25),(10.01,10.02,2,.25),(10.20,10.25,3,.20),(15.0,15.30,2,.25)]:
  val=cellT0(a0,b,C,U); print("72 cell",a0,b,C,"logB/P<=",val,"gap",a0-val)
# ---- Addendum 1: shifted moment bound (ChatGPT cross-audit 7979522171)
import random
random.seed(1)
for _ in range(20000):
  f=10**random.uniform(0,2); Y=10**random.uniform(1,6); M=10**random.uniform(.5,5); k=2
  sec=min(1/f,(f*Y)**k/(f*M**(2*k)))
  assert sec<=Y/M**k*(1+1e-9)
print("k=2: min(1/f,(fY)^2/(f M^4)) <= Y/M^2 on 20000 samples")
fy=1e6
for k in (3,4):
  M=fy**.5; f=1.0; Y=fy
  print("k",k,"loss at M=(fY)^1/2:",min(1/f,(f*Y)**k/(f*M**(2*k)))/(Y/M**k),"=(fY)^(k/2-1)",fy**(k/2-1))
v=2/3; print("u=5/6 transfer: critical 5v/4 =",5*v/4,"; high-region x+a >=",5/3-(v+.015))
# ---- Addendum 2: mixed direct/dual criterion sum_i min(a_i,1-a_i) <= 1 (comment 7980943729)
for a in [(4/5,1/5,1/2),(1/2,1/2,1/2),(.6,.6,.3)]:
  print("exps",a,"all-direct",sum(a),"all-dual",sum(1-x for x in a),"mixed",sum(min(x,1-x) for x in a))
# prefactor bookkeeping: H^{-#dual} prod_direct M^{-2} * A*B == prod M^{-1}
import itertools
H=10**6
for Ms in itertools.product([10,10**2.5,10**4,10**5.5],repeat=3):
  dual=[M*M>H for M in Ms]
  pref=1;AB=1
  for M,d in zip(Ms,dual):
    if d: pref/=H; AB*=H/M
    else: pref/=M*M; AB*=M
  prodM=Ms[0]*Ms[1]*Ms[2]
  assert abs(pref*AB*prodM-1)<1e-9
print("prefactor*AB = 1/prod M on 64 length triples")
# ---- Addendum 3: three-giant dichotomy for the large-conductor AP3 step (comment 7982547114)
d0=.01;K=5/3;rho=d0/100;eta=rho/10;om=eta/100;v=K-1+om/10
worst={}
n=0
for i in range(0,121):
  t=.5+d0+i*(1/6)/120
  for j in range(0,121):
    u=t+j*(1/6)/120
    for k in range(0,121):
      z=u+k*(1/6)/120
      if K-t-u-z<d0: continue
      n+=1
      for (p0,a0) in ((t,u),(u,t),(z,t)):
        L0=v+eta-a0;U0=K-v-eta-a0
        for name,val in (("L0>0",L0),("2L0<U0",U0-2*L0),("2U0>p0",2*U0-p0),("U0>.005",U0-.005)):
          worst[name]=min(worst.get(name,9),val)
      g1=1-u-eta-om/10;g2=1-t-eta-om/10
      G=g1+2*g2;x=K-G
      for name,val in (("min g - x",min(g1,g2)-x),("min g-(v+1/6-rho)/2",min(g1,g2)-(v+1/6-rho)/2),
                       ("repl exp",-(1/3-t+v-(K-t)/2)),("t_j<v",v-u),("t_k+beta<v",v-(K-t-u))):
        worst[name]=min(worst.get(name,9),val)
print("AP3 dichotomy: admissible triples",n)
for kk,vv in worst.items(): print("  min margin",kk,round(vv,5))
print("  large-conductor exponent w+v-K/2 at w=1/6-rho:",1/6-rho+v-K/2)
# ---- Addendum 4: AP3 on 5/3<=K<=7/4 (comment 7984176182)
from fractions import Fraction as Fr
def ap3_band(K,d):
  rho=d/100;eta=rho/10;om=eta/100;v=K-1+om/10;V=v+2*eta;e=om/10+2*eta
  b=max(0,7*K/3-4);lam=1-K/2-b/2-rho
  m={}
  def upd(k,x): m[k]=min(m.get(k,9),x)
  N=40;h=(K-d-3*(.5+d))
  for i in range(N+1):
   for j in range(N+1):
    for k in range(N+1):
      t=.5+d+h*i/N/3; u=t+(h*j/N)/3; z=u+(h*k/N)/3; S=t+u+z
      if S>K-d+1e-12: continue
      upd("repl",-(2*lam+v-K/2-t/2))
      upd("p_j<v",v-(S-t-z)); upd("p_k+beta<v",v-(K-t-u))
      for (p,a) in ((t,u),(u,t),(z,t)):
        L=V-a;U=K-V-a
        upd("L>0",L);upd("2L<U",U-2*L);upd("2U>p",2*U-p);upd("p>L",p-L);upd("U>.005",U-.005)
      g1=1-u-e;g2=1-t-e;x=K-g1-2*g2
      upd("large-f exponent",-(lam+v-K/2+max(0,x-g2)/2))
      if S>=3*(K-1)-.5+3*d:
        upd("sc 2L<U",(S+t)-3*V); upd("sc 2U>p",(t+2*t)-2*V)
        G1=t+z-V;G2=u+z-V;G3=u+z-V;xx=K-G1-G2-G3
        upd("small-f exponent",-(om+v-K/2+max(0,xx-G3)/2))
  return lam,m
for K in (5/3,12/7,7/4):
  lam,m=ap3_band(K,.01)
  print("AP3 band K=%.4f level lambda=%.5f (2/lambda=%.3f)"%(K,lam,2/lam), {k:round(v,4) for k,v in m.items()})
