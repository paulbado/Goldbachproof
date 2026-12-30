"""Rational quadrature and finite arithmetic checks for a cofactor-prime debit.
This certifies the constants/identities, not BV or Goldbach."""
from fractions import Fraction as F
from math import isqrt
from random import Random
c=F(5,24); S0=F('1.295'); S1=F('1.414')
K0=F(5,3); K1=F(42,25)
B=10**12; step=F(1,20000)
budget=F(7,6)

def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
def logs(r,n=24):
    assert r>=1
    z=(r-1)/(r+1)
    l=2*sum((z**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    return l,l+2*z**(2*n+1)/((2*n+1)*(1-z*z))

def cells(a,b):
    while a<b:
        d=min(a+step,b)
        yield a,d
        a=d

def H(K,t,count=False):
    a,b=K-S1,K-S0
    x=max(a,t)
    if x>=b:return F(0),F(0)
    l,h=logs((F(1,2)-x)/(F(1,2)-b))
    if count:return 2*l,2*h
    return 2*(b-x)+2*(K-F(1,2))*l,2*(b-x)+2*(K-F(1,2))*h

def integ(K,cap=True,count=False):
    lo=hi=0
    for a,b in cells(c,K-S0):
        l=H(K,b,count)[0]; h=H(K,a,count)[1]
        if cap:
            C=(K-F(1,2))/S0 if count else K-F(1,2)
            l=min(l,C);h=min(h,C)
        # both integrands H(t)/t and min(C,H(t))/t nonincreasing:
        lo+=floor(B*(b-a)*l/b);hi+=ceil(B*(b-a)*h/a)
    return F(lo,B),F(hi,B)

def smooth(K,theta):
    lo=hi=0
    for a,b in cells(K-S1,K-S0):
        l=2*(K-b)/(theta-a)*(1-logs(b/c)[1])
        h=2*(K-a)/(theta-b)*(1-logs(a/c)[0])
        assert 0<l<=h
        lo+=floor(B*(b-a)*l);hi+=ceil(B*(b-a)*h)
    return F(lo,B),F(hi,B)

for K in [K0,K1]:
    old=integ(K,False)
    new=integ(K)
    cnt=integ(K,True,True)
    print("K",float(K),"old",tuple(map(float,old)),"new",tuple(map(float,new)),
          "count",tuple(map(float,cnt)),"saving >",float(old[0]-new[1]))
    assert old[0]>new[1]
    if K==K0:
        assert new[1]<F('.565') and old[0]-new[1]>F('.17')
    else:
        assert new[1]<F('.628') and old[0]-new[1]>F('.25')
    for theta in [F(5,8),F('.67')]:
        sm=smooth(K,theta)
        print("smooth at theta",float(theta),tuple(map(float,sm)),
                    "combined",tuple(map(float,(sm[0]+new[0],sm[1]+new[1]))))

# Uniform conditional comparison: marked bound maximal at K1.
# Smooth density for theta=.67 decreases with w (and hence K).
theta=F('.67'); wmax=K1-S0
assert 2-theta/wmax-logs(wmax/c)[0]<0
uniform=integ(K1)[1]+smooth(K0,theta)[1]
print("uniform conditional cap",uniform,float(uniform),"gap",float(budget-uniform))
assert uniform<budget
# At ideal level 5/8 smooth-only, the full generous expression still
# exceeds the budget at K1, i.e. these caps alone do not yield exclusion.
assert integ(K1)[0]+smooth(K1,F(5,8))[0]>budget

# Verify the finite identity of the conditional debit on actual integers.
# For each sampled n, p mark, and high pair with exponent in I, check the
# stronger product inequality d*p*q*r<=n for the distinct low factors d.
def fac(n):
    out=[]
    for p in range(2,isqrt(n)+1):
        if p*p>n:break
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
    if n>1:out.append(n)
    return out
def prime(n):return n>=2 and fac(n)==[n]
# n is real N-ell, with odd prime labels.
P=1009; K=K1
rng=Random(20261230)
# use integer heights satisfying exact band, avoiding approximate exponents
Ns=[]
L0,L1=int(P**(5/3)),int(P**1.68)
for i in range(60):
    N=2*rng.randrange((L0+2)//2,L1//2)
    if N**3>=P**5 and N**25<=P**42:Ns.append(N)
ps=[p for p in range(3,P+1,2) if prime(p)]
checks=hits=0
for N in Ns:
    for ell in ps:
        n=N-ell
        fs=fac(n)
        hi=[q for q in fs if q*q>P and q<=P]
        for p in fs:
            if p**24<=P**5 or p**200>P**77:continue
            # r <= sqrt(P)/p (the unshortened finite test).
            d=1
            for r in fs:
                if r!=p and (p*r)**2<=P:d*=r
            assert n%(p*d)==0
            pairs=[q*r for i,q in enumerate(hi) for r in hi[i+1:]
                   if (q*r)**200>=P**259 and (q*r)**500<=P**707]
            assert len(pairs)<=1
            if pairs:
                qr=pairs[0]
                assert n%(p*d*qr)==0 and p*d*qr<=n
                hits+=1
            checks+=1
print("finite conditional log-product checks",checks,"with high pairs",hits)
assert checks>1000 and hits>0
