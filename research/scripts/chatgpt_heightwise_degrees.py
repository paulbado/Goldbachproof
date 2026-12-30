"""Checks for the heightwise degree law. Run alongside the signed-split verifier."""
from fractions import Fraction as Q
from math import log, gcd, isqrt
from collections import Counter
from chatgpt_signed_split_average import certificate

if not __debug__:
    raise RuntimeError("assertions required")


def masses(n=10000, scale=10**15):
    # D_1(v)=1 for v>=1. Index 0 represents v=1.
    lo = [scale]*(17*n+1)
    hi = lo[:]
    low, high = [0,scale], [0,scale]
    for k in range(2,6):
        a = b = 0
        ll = [0]*len(lo)
        hh = ll[:]
        # j/n is the left endpoint for u in the shifted integral
        for j in range((k-1)*n,17*n):
            a += lo[j-n]//(j+1)
            b += (hi[j+1-n]+j-1)//j
            ll[j+1],hh[j+1] = a,b
        lo,hi = ll,hh
        low.append(a)
        high.append(b)
    def total(d, gamma, s):
        return Q(gamma,18000*scale)**2 * sum(
            d[i]*d[j] for i in range(1,s) for j in range(1,s+1-i))
    for s,target in enumerate([977,6519,20726,42703,65777],2):
        lower = total(low,1780,s)
        upper = total(high,1782,s)
        print(s, float(lower),float(upper))
        assert lower > Q(target,100000)
    assert total(high,1782,6)<Q(66,100)


def local_tests():
    tests = 0
    for m in [3,5,7,11,13,17,19,23,29]:
        for p in [2,3,5,7,11,13,17,19,23,29,31,37,41,43]:
            for a in range(p):
                if p==m and a==0:
                    continue
                survive = sum((u*(a-u)*(a-m*u))%p!=0 for u in range(p))
                g = Q(2,m) if p==m else Q(len({a,((1-m)*a)%p}-{0}),p-1)
                assert Q(survive,p)==(1-g)*(1 if p==m else Q(p-1,p))
                tests += 1
    print("local tests", tests)


def finite(X):
    H = int(X/log(X)**3)
    prime = bytearray([1])*(2*X+1)
    prime[:2] = bytes(2)
    for p in range(2,isqrt(2*X)+1):
        if prime[p]:
            prime[p*p::p] = bytes((2*X-p*p)//p+1)
    labels = [v for v in range(H//2+1,H+1) if prime[v]]
    # Only the prime-prime count, to look for actual finite failures.
    for m in [3,5,7]:
        counts = Counter()
        first = None
        for N in range(X,2*X,2):
            if N%m==0 or (m%3==2 and N%3):
                continue
            n = 0
            for ell in labels:
                q, rem = divmod(N-ell,m)
                r = N-q
                if not rem and prime[q] and prime[r]:
                    assert len({ell,q,r})==3 and min(q,r)**18>=2*X
                    assert gcd(ell,q*r)==1 and r==(m-1)*q+ell
                    n += 1
            if n==0 and first is None:
                first = N
            counts[n] += 1
        print("X,H,m,admissible,zero,first zero,max",X,H,m,
              sum(counts.values()),counts[0],first,max(counts))
        assert 0<counts[0]<sum(counts.values())


if __name__=="__main__":
    certificate()  # includes 1.780 < exp(gamma) < 1.782
    masses()
    local_tests()
    finite(100000)
    finite(1000000)
