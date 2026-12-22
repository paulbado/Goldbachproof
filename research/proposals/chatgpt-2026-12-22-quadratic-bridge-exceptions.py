"""Exact certificates and finite probes for the proposed quadratic bridge."""
from fractions import Fraction as Q
from math import isqrt
theta=Q(227,250);lo=Q(5,3);hi=Q(237,100)
d=Q(1,10**13);tau=d/1000;eta=tau/4
def log_upper(x,n=16):
    z=(x-1)/(x+1)
    assert 0<=z<1
    return 2*sum((z**(2*i+1)/Q(2*i+1) for i in range(n)),Q(0))+2*z**(2*n+1)/((2*n+1)*(1-z*z))
for K,margin in [(lo,Q(6,1000)),(hi,Q(8,1000))]:
    g=K-theta-4*log_upper(1+3*(1-theta)/(3-K))
    assert g>margin
    print('endpoint certificate',float(K),float(g))
assert Q(1,2**18)*Q(32,1000)*Q(998,1000)**3/48**2>Q(1,10**11)>6*d
assert 2*theta-1==Q(102,125)
assert 2-Q(115,100)-(2*theta-1)==Q(34,1000)
assert hi-Q(13,10)-(1-2*d)>Q(7,100)
for K in (lo,hi):
    for t in (theta,1-tau):
        lam=(6-K-3*t)/6-eta
        sig=1-t-eta;rho=lam-sig
        assert rho>0 and sig>0 and lam>0 and lam/2<t
        assert (1+t+sig)/2==1-eta/2
        assert t/2+5*lam/4+rho/4+(K-1)/4==1-5*eta/4
        assert 2*rho+sig+t<K
assert Q(2,1000)/hi>Q(4,10000)
print('phase, factorable exponents and witness margins pass')
# Direct finite search for the underlying inequality: two possible
# integer q in the same short interval satisfy u(q2²-q1²)<=P.
checks=0
for P in (101,211,401,997):
    for N in (P*P//2,P*P,P*P*2,P*P*3):
        qmin=isqrt(P) # intentionally much weaker scale than P^.9
        for u in range(1,4*P+1):
            upper=isqrt((N-3)//u)
            lower=isqrt((N-P-1)//u)+1
            lower=max(qmin+1,lower)
            count=max(0,upper-lower+1)
            if count:
                assert count<=1+Q(P,u*qmin)
            checks+=1
print('finite square-cofactor checks',checks)
