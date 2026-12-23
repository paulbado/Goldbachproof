from fractions import Fraction as F
from itertools import product
table=[(680,700,3650,'ssm'),(700,720,3200,'ssm'),(720,740,2750,'ssm'),(740,760,2300,'ssm'),(760,780,1850,'ssm'),(780,800,1380,'mss'),(800,820,1150,'abss'),(820,840,950,'abss'),(840,860,680,'abss'),(860,880,410,'abss'),(880,900,340,'abss1'),(900,910,265,'abss1'),(910,920,185,'abss1'),(920,922,170,'abss1')]
eta=F(1,100000); xi=F(1,1000000)
total=0
assert __debug__
for l,u,d,order in table:
 D=d*xi
 vals=[]
 for K,t in product([F(5,3),F(168,100)],[F(l,1000),F(u,1000)]):
  lam=1-K/6-t/2+D
  sig=1-t-eta
  rho=lam-sig
  j=K+rho+lam-1-t+xi
  E=6*D+30*xi
  r=len(order)
  cost={'s':sig,'m':2*rho,'a':rho,'b':rho,'1':0}
  vals+= [j-cost[c]-2**i*E for i,c in enumerate(order,1)]
  vals+=[(r+1)*j-1+eta-(4*2**r-2)*E,1-eta-E/4-(r-1)*j-2*E,sig-E/4-E,K-2*rho-sig-t,rho,lam,t-lam]
  assert min(vals)>F(18,10000) and eta>xi and K-2*rho-sig-t>F(29,100)
  for a in [F(0),E/2,E]:
   e=E-a
   assert lam+xi+3*t/4+(j-a-e)/4==1-15*xi/4
   assert (r+1)*(j-a)-1+eta>(4*2**r-2)*e
   assert 1-eta-E/4-(r-1)*(j-a)>2*e
   assert all(j-a>cost[c]+2**i*e for i,c in enumerate(order,1))
 z=1-F(5,3)/6-F(l,2000)
 total+=2*D*F(u-l,1000)/(z*(z+D))
 print(l,u,d,order,float(min(vals)))
print(float(total))
assert total>F(622,100000)
assert all(i[1]==j[0] for i,j in zip(table,table[1:]))
from math import gcd,pi,sqrt
from random import Random
from cmath import exp
from functools import lru_cache
def phase(n,m):
    return exp(2j*pi*(n%m)/m)
@lru_cache(None)
def kloosterman(A,j,m):
    return sum(phase(A*pow(x,-1,m)+j*x,m) for x in range(m) if gcd(x,m)==1)
def crt(A,j,m,s):
    return (kloosterman(A*pow(s,-1,m),j*pow(s,-1,m),m)
           *kloosterman(A*pow(m,-1,s),j*pow(m,-1,s),s))
rng=Random(2304)
counts=[0,0,0,0]
for _ in range(4000):
    m,s=rng.choice([(3,5),(15,7),(35,3),(21,5),(33,7),(5,21),(3,55)])
    q=rng.randrange(2,171)
    B=rng.randrange(1,40000)*rng.choice([-1,1])
    M=m*s
    if gcd(q,M)==1:
        x=phase(B*pow(M,-1,q),q)
        y=phase(-B*pow(q,-1,M),M)*phase(B,q*M)
        assert abs(x-y)<1e-10
        counts[0]+=1
    j=rng.randrange(-200,200)
    assert abs(kloosterman(-B,j,M)-crt(-B,j,m,s))<1e-9
    counts[1]+=1
    if gcd(B,M)>1:counts[2]+=1
    s2=rng.choice([5,7,11,13,17])
    if s2!=s and gcd(s2,m)==1:
        # Full cross product can be split even if gcd(s,s2)>1.
        def factors(j):
            def k(d,c):return kloosterman(-B*pow(c,-1,d),j*pow(c,-1,d),d)
            return (k(m,s)*k(m,s2).conjugate(), k(s,m), k(s2,m).conjugate())
        z=factors(j)
        assert abs(z[0]*z[1]*z[2]-kloosterman(-B,j,M)*kloosterman(-B,j,m*s2).conjugate())<1e-8
        for i,d in enumerate([m,s,s2]):
            assert abs(z[i]-factors(j+d)[i])<1e-8
        counts[3]+=1
print('reciprocity, CRT, nonunits, cross products:',counts)
# Finite moving-average Cauchy inequality, including arbitrary bounded
# periodic factors. Compare both sides exactly with integer data.
for _ in range(3000):
    J=rng.randint(10,120)
    d=rng.randint(1,J)
    H=rng.randint(1,J//d)
    a=[rng.randint(-1,1) for j in range(d)]
    f=[rng.randint(-8,8) for j in range(J)]
    S=sum(a[j%d]*f[j] for j in range(J))
    C=sum((H-h)*abs(sum(x*y for x,y in zip(f,f[d*h:]))) for h in range(1,H))
    assert H**2*S**2<=(J+(H-1)*d)*(H*sum(x*x for x in f)+2*C)
print('3000 stride tests passed')
theta=F(90704,100000)
gain=F(0)
for l,u,d,_ in table:
    left=max(theta,F(l,1000))
    if left>=F(u,1000):continue
    z=1-F(5,18)-left/2
    gain+=2*d*xi*(F(u,1000)-left)/(z*(z+d*xi))
assert gain>F(83,10**6)
assert 2*theta-1==F(81408,100000)
for K in [F(5,3),F(168,100)]:
    x=3*(1-theta)/(3-K)
    assert 0<x<1
    upper=sum((-1)**(k+1)*x**k/k for k in range(1,30))
    assert K-theta-4*upper>-F(77,10**6)
    print('critical tail, certified saving and net margin',float(gain),float(K-theta-4*upper+gain))
