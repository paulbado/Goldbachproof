"""Exact rational scalar certificates and finite tests of divisor-preserving transport."""
from fractions import Fraction as F
from math import isqrt
from bisect import bisect_right

SCALE=10**12
def log_unit(x):
    assert 1 <= x <= 2
    t=(x-1)/(x+1); p=t; a=F(0)
    for k in range(10):
        a+=2*p/(2*k+1); p*=t*t
    return a,a+2*p/(21*(1-t*t))
LOG2=log_unit(F(2))
def log_bounds(x):
    assert x>=1
    k=0
    while x>=2:
        x/=2; k+=1
    a,b=log_unit(x)
    return a+k*LOG2[0],b+k*LOG2[1]
def down(x):
    z=x*SCALE
    return z.numerator//z.denominator
def up(x):
    return -down(-x)
K=F(1667,1000)
def lam(t):
    return max((14-K-10*t)/14,1-K/6-t/2)-F(1,2000)
def u(t): return 2*lam(t)/7
strips=[(F(14,25),F(7,10)),(F(41,50),F(19,20))]
delta=F(1,200); tau=F(1,100000)
def alpha(t): return lam(t)+delta
a,b=strips[0]; c,d=strips[1]
assert b<4*K/9<c
assert F(1,4) < alpha(d) < alpha(a) < F(1,2)
assert 8*11**2 > 31**2 # successive selected M ratio -> 2^(3/2)>31/11
# Odd Liouville background has ZERO mass on even Omega transported composites.
assert 2*F(7,10)*F(3,4)*F(31,20)<F(5,3)
width=(b-a+d-c)/3
# Global prime label cap: background plus uniform redistribution to large prime labels.
assert 2*(F(1,2)-width)+2*width/alpha(d) < F(5,3)
# Total prime mass, with actual retained endpoints (conservative lower).
prime_lower=2*(F(1,2)-2*tau-width)+sum(2*(r-l)/(3*alpha(l)) for l,r in strips)
assert prime_lower>F(128,100)>F(7,6)
print("Prime incidence coefficient lower",float(prime_lower))
# The inner integrand is bounded by its decreasing log at the left/right
# endpoint and respectively the minimum/maximum of the positive denominator.
def b3_bound(v, upper, n=150):
    H=(1-3*v)/n; z=0
    for j in range(n):
        x=v+j*H; y=x+H
        if upper:
            denom=min(x*(1-x),y*(1-y))
            z+=up(H*log_bounds((1-x-v)/v)[1]/(3*denom))
        else:
            denom=F(1,4) if x<=F(1,2)<=y else max(x*(1-x),y*(1-y))
            z+=down(H*log_bounds((1-y-v)/v)[0]/(3*denom))
    return F(z,SCALE)
def integral(a,b,upper,n=150):
    H=(b-a)/n
    return F(sum((up if upper else down)(H*b3_bound(u(a+(j+int(upper))*H),upper))
                 for j in range(n)),SCALE)
full=integral(F(1,2),F(1),True)
strip=sum(integral(a,b,False) for a,b in strips)
bound=2*(full-strip/3)
assert bound < F(147,100) < F(194,100)
print("Full triple label mean upper",float(full))
print("Selected strip triple label mean lower, before thinning",float(strip))
print("Transported composite coefficient upper",float(bound))

# Finite exact transport checks (NOT an asymptotic test).
for P,M,D in [(10007,97,49),(20011,121,63),(50021,197,101)]:
    spf=list(range(P+1))
    for p in range(2,isqrt(P)+1):
        if spf[p]==p:
            for n in range(p*p,P+1,p):
                if spf[n]==n:spf[n]=p
    om=[0]*(P+1)
    for n in range(2,P+1):om[n]=om[n//spf[n]]+1
    primes=[n for n in range(3,P+1,2) if spf[n]==n]
    i=bisect_right(primes,M)
    source=[n for n in range(3,M+1,2) if om[n]%2]
    weights=[F(0)]*(P+1) # omit common scalar 2P w_Q/M
    small_prime_labels=set()
    for n in source:
        if om[n]==1 and n>D:
            dest=primes[i:]
        else:
            dest=[n*r for r in primes[i:bisect_right(primes,P//n)]]
        assert dest
        for l in dest:
            weights[l]+=F(1,len(dest))
            assert 3<=l<=P and l%2
            if om[l]>1:
                assert om[l]%2==0 # disjoint from odd-Omega background
            if om[l] in (2,3):
                assert om[n]==1 and n<=D and om[l]==2
                small_prime_labels.add(l)
    for d in range(1,D+1,2):
        assert sum(weights[d::d])==sum(n%d==0 for n in source)
    assert sum(weights[l] for l in small_prime_labels)==sum(om[n]==1 and n<=D for n in source)
    print("Divisor transport exact: P,M,D",P,M,D,"odd divisors checked",(D+1)//2)
