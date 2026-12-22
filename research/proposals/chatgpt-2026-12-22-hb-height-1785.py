"""Exact checks of finite inequalities, not a check of analytic inputs."""
from fractions import Fraction as F
from math import factorial, log
import random
g1, g2 = F(139,625000), F(209,1000000)
k1,k2,k3,k4=F(357,20),F(719,40),F(73,4),F(47)
eps=F(1,10**9)
def g3(K):return F(249,1000)/(2*K*(2*K-1))
def der2(K):return 1+(K-F(19959,10000))/F(4994,10000)
def der1(K):return (K-F(9979,10000))/F(65,100)
count=0
def check(x):
    global count
    assert x
    count+=1
for K,b in [(k2,33),(k3,34)]:
    check(der1(K)<b);check(der2(K)<b)
# Affine inequalities for third band: both endpoints suffice.
for K in (k3,k4):
    check(der1(K)+2<2*K);check(der2(K)+2<2*K)
for D,g in [(34*33,g1),(35*34,g2),(94*93,g3(k4))]:
    check(F(2497,10000)/D-eps/2>g)
    check(F(65,100)/D-eps>g)
check(F(1,2000)>g1>=g2>=g3(k3)>=g3(k4)>0)
check(F(2,3)*(F(1,1000)+g1)<F(82,100000))
check(2*g1<F(45,100000))
# e^(K-.003-.5) > 27/(4g)^2. Exact positive partial series.
def series(x,n=70):
    return sum((x**j/F(factorial(j)) for j in range(n+1)),F(0))
a=F(20085,1000)
check(series(F(3),20)>a)
for K,g in [(k1,g1),(k2,g2),(k3,g3(k3))]:
    x=K-F(503,1000)
    check(series(x)>27/(4*g)**2)
    r=x-15
    b=F(int(series(r,20)*10**6),10**6)
    check(series(r,20)>=b)
    check(a**5*b>27/(4*g)**2)
    print("endpoint",K,"gamma",g,"remainder",r,"exp lower",b,
          "U",0.5+2*log(1/(4*float(g)))+3*log(3))
    check(2/K+4/(2*K-1)<1)
# Derivative exponents, including the exceptional k=3 case. 
for n in range(500,94001,13):
    alpha=F(n,1000)
    k=max(3,alpha.numerator//alpha.denominator+2)
    d=k-alpha
    goal=min(F(1,18),F(1,k*(k-1)))
    check(min(d/F(k*(k-1)),F(1,k*(k-1)),
              F(2,k*(k-1))-2*d/F(k*k*(k-1)))>=goal)
print("exact scalar checks",count)
# van der Corput inequality for arbitrary integer complex coefficients,
# with interval truncation from mv in I and all pair correlations kept.
rng=random.Random(20261222)
def norm2(z):return int(z.real)**2+int(z.imag)**2
trials=0
for n in range(1,41):
    for R in range(1,n+2):
        for _ in range(5):
            a=[complex(rng.randint(-5,5),rng.randint(-5,5)) for j in range(n)]
            lo,hi=sorted([rng.randrange(n+1),rng.randrange(n+1)])
            a=[z if lo<=j<hi else 0j for j,z in enumerate(a)]
            s=norm2(sum(a))
            corr=R*sum(norm2(z) for z in a)
            for h in range(1,R):
                c=sum((a[j+h]*a[j].conjugate() for j in range(n-h)),0j)
                corr+=2*(R-h)*int(c.real)
            # Stronger exact zero-extension version.
            assert R*R*s<=(n+R-1)*corr
            # Confirm the autocorrelation expansion independently.
            shift_energy=sum(norm2(sum((a[v+h] for h in range(R)
                                 if 0<=v+h<n),0j)) for v in range(1-R,n))
            assert corr==shift_energy
            trials+=1
print("integer-complex weighted-shift checks",trials)
