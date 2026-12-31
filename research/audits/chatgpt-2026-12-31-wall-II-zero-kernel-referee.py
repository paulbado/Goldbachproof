"""Independent exact checks: no floating point in assertions.
These check finite identities, not asymptotic prime distribution.
"""
from fractions import Fraction as F
from math import gcd, comb, lcm
from functools import lru_cache
from itertools import product
from random import Random

@lru_cache(None)
def div(n):
    return tuple(d for d in range(1,n+1) if n%d==0)
@lru_cache(None)
def phi(n):
    return sum(gcd(k,n)==1 for k in range(1,n+1))
@lru_cache(None)
def mu(n):
    return 1 if n==1 else -sum(mu(d) for d in div(n) if d<n)

# Projection to primitive characters via ordinary character orthogonality:
# for unit x and a unit target r, sum_{chi^* mod f} chi(x)conj(chi(r))
# = sum_{g|f}mu(f/g)*phi(g)*1_{x=r mod g}. For nonunit x it is zero.
def primitive_trace(f,x,r):
    if gcd(f,x)!=1: return 0
    return sum(mu(f//g)*phi(g)*((x-r)%g==0) for g in div(f))

Ncases=0
for d in range(1,51):
    if not mu(d):continue
    for N in range(1,31):
        e=gcd(d,N); b=d//e
        assert gcd(b,N//e)==1
        assert sum(F(mu(c),c) for c in div(b)) == F(phi(b),b)
        for qr in (1,7,11,77,53*53,53*59):
            if gcd(qr,d)!=1:continue
            for v in range(1,41):
                target=int((N-qr*v)%d==0)
                if v%e:
                    assert not target
                else:
                    z=v//e
                    trace=sum(primitive_trace(f,qr*z,N//e)*sum(mu(c) for c in div(b//f) if z%c==0) for f in div(b))
                    assert trace==target*phi(b),(N,d,qr,v)
                Ncases+=1

# The weights are obtained by Möbius inversion, with no numerical minimizer.
Wcases=0
for Y in range(2,55):
    L=[d for d in range(1,Y) if mu(d)]
    G=sum(F(1,phi(d)) for d in L)
    y={d:F(mu(d),phi(d))/G for d in L}
    weights={d:d*sum(mu(j//d)*y[j] for j in L if j%d==0) for d in L}
    assert weights[1]==1
    assert all(abs(v)<=1 for v in weights.values())
    assert sum(weights[d]*weights[e]/lcm(d,e) for d in L for e in L)==1/G
    assert all(sum(weights[d]/d for d in L if d%l==0)==y[l] for l in L)
    Wcases+=len(L)

# Local divisor-norm bound by surjectivity of matrix marginals.
for k in range(1,15):
    for exponent in range(60):
        assert comb(k+exponent-1,exponent)**2<=comb(k*k+exponent-1,exponent)

rng=Random(3489257)
for j in range(1000):
    n=rng.randint(1,18)
    w=[F(rng.randint(0,20),13) for _ in range(n)]
    X=sorted(F(rng.randrange(50),7) for _ in range(n))
    Y=sorted(F(rng.randrange(50),11) for _ in range(n))
    assert sum(wi*xi for wi,xi in zip(w,X))*sum(wi*yi for wi,yi in zip(w,Y))<=sum(w)*sum(wi*xi*yi for wi,xi,yi in zip(w,X,Y))

# Independent rederivation of exponent endpoint margins.
K0,K1=F(5,3),F('1.68'); eps=F('.00001')
s0,s1=F('1.2909'),F('1.4141'); alpha=F('.001')
theta=K1-1+eps; D=theta+2*alpha
z0=K0-s1-alpha
# positive parts of 2 cofactor moment branches, k3 always no additive
assert 3*z0-D>0
assert F('1.365') - 2*D == F('.00098')
assert s0-F(25,14)*D==F('.073025')
assert (F(1,5)*(F(9,5)*D-s0)) == -F('0.0126564')
pos=F(1,5)*(F(9,5)*D-F('1.365'))+(D-2*(K0-F('1.365')-alpha))/4
assert pos == -F(219217,30000000)
# high-t large-conductor four branches
assert (theta-F('.68005'))/2 == -F('.00002')
assert (F('.9142')-1+eps)/2==-F('.042895')
assert K1/2-1+eps+F('.1599')==-F('.00009')
assert F(3,2)*F('.4999')-D==F('.06784')
assert K0-F('.9142')-alpha-D==F(20837,300000)

# Balanced core; D now retains K dependence in 3z-D.
lam=F('.0595'); s1=F('1.3604')
Dmax=theta+2*lam
assert 2*K0-3*s1+1-eps-3*lam==F(22087,300000)
assert F(3,2)*F('.6107')-Dmax==F('.11704')
assert s0-F(5,6)*F('2.02')*theta>F('.14')
assert 1-2*F(5,6)*F('2.02')*F('.17')>F('.42')
assert F('.17')*(F(9,5)*theta-s0)+F('.08')*lam==-F('.00660994')
assert F('.3')*(F(3,4)*F(30,13)*theta-s0)+lam/2 == -F(23077,5200000)
# E* convex h-branch and monotonic h>=.25.
# A'(h)=26/(4-6h)^2 and A''(h)=312/(4-6h)^3 > 0.
h=F('.17'); A=(7-4*h)/(4-6*h)
assert A==F(316,149) and 2*h*A<1 and A>1
assert h*(A*theta-K1)<-F('.04')
assert F('.25')*(F(12,5)*Dmax-K1)-lam == -F('.000094')
assert 3*Dmax/(1+F(1,4))**2-K0+lam == -F(274003,3750000)

# Rectangular stress test, no certified aggregate extrema by sampling alone.
# Allow all (s, K, a, x) in the envelope, including many tuples without
# actual geometry, to check the claimed min(E2,E3).
Epow=lambda d,h,k,K,a,x,s: -a-x+h*((1-F(1,2*k))*d*(K-1+eps+2*a)-s)+max(F(0),K-1+eps+2*a-k*(K-s-x))/(2*k)
count=0
for i,j,p,q,r in product(range(5),range(9),range(11),range(5),range(5)):
    K=K0+(K1-K0)*F(i,4); s=s0+(s1-s0)*F(j,8)
    h=F(p,20); a=lam*F(q,4); x=(lam-a)*F(r,4)
    d=min(F(12,5),3/(1+h))
    if h<=F(1,3): d=min(d,max(F('2.01'),3/(2-3*h)))
    assert min(Epow(d,h,k,K,a,x,s) for k in (2,3)) <= 0, (K,s,h,a,x,d)
    count+=1

# Closed-form exact I-weight certificate via rational atanh-series enclosure.
a,b,T=F('1.291'),F('1.414'),F('.6801')
M,C=F(20000,1599),F(4000,119)
assert a>T+F(1,2) and a<2*T<b and M<C

def log_bounds(x, n=18):
    assert x>=1
    r=(x-1)/(x+1)
    L=2*sum(r**(2*k+1)/(2*k+1) for k in range(n))
    return L,L+2*r**(2*n+1)/((2*n+1)*(1-r*r))
la,ua=log_bounds(2*a-1); lb,ub=log_bounds(2*b-1)
lT,uT=log_bounds(T/(a-T))
Ilo=((2*b-1)*(lb-1)-(2*a-1)*(ua-1))/2
Ihi=((2*b-1)*(ub-1)-(2*a-1)*(la-1))/2
Jlo=2*T-a-(a-T)*uT
Jhi=2*T-a-(a-T)*lT
Wlo=M*Ilo+(C-M)*Jlo; Whi=M*Ihi+(C-M)*Jhi
assert F('0.896492831848')<Wlo<Whi<F('0.896492831849')
assert F(7,6)-Whi>F('.270173834817')
print('Modular',Ncases,'Selberg',Wcases,'kernel 1000','stress',count)
print('I-weight closed-form upper',float(Whi),'strict gap',float(F(7,6)-Whi))
