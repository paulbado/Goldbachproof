"""Explicit tail certificate and central-score checks. Standard Python 3.9+."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import factorial, isqrt, prod


def certificate():
    # sqrt(2) in (1.414,1.415), log(2)>.69 via atanh.
    assert 1414**2 < 2*1000**2 < 1415**2
    assert 2*(Q(1,3)+Q(1,81)) > Q(69,100)
    assert Q(3,2)-Q(1415,1000) > Q(1,12)
    # Bound exp(x) with the positive Taylor series and geometric tail.
    def upper(x):
        return (sum(x**i/factorial(i) for i in range(30))
                + x**30/factorial(30)/(1-x/31))
    assert upper(Q(1)) < 3 and upper(Q(3)) < 21
    # pi>3.1 (Archimedes). High band norm < .31.
    assert Q(7,24)/Q(31,10) < Q(31,100)**2
    c = Q(283,100)*upper(Q(4500,1414))/(Q(3,2)*Q(69,100))
    assert c < 68
    assert Q(16,3)*(1+Q(31,100)*68) < 120
    # T below the break uses ratio 2^(-11/12), above uses 2^(-1/12).
    assert Q(53,100)**12 > Q(1,2048) and Q(945,1000)**12 > Q(1,2)
    assert Q(100,47)+Q(1000,55) < 21
    high = 8*120*9*Q(8,9)**120
    assert high < Q(63,10000)
    b = Q(1,10**7)
    assert b**12 > Q(480,10**90)
    edge = 8*Q(16,3)*(3+Q(31,100)*21*21)*b
    assert edge < Q(6,10000)
    assert high + edge < Q(7,1000)
    print("upper bounds (rounded for display)",float(high),float(edge),float(high+edge))


def g(coords, t):
    out = {0:1}
    for v in coords:
        for s,a in list(out.items()):
            out[s+v] = out.get(s+v,0)-a
    return sum(a*max(0,t-s) for s,a in out.items())


def shapes():
    tested = 0
    for k in range(2,9):
        vals = []
        for v in combinations_with_replacement(range(1,11), k):
            x = tuple(2*i for i in v)
            t = sum(v)
            score = g(x,t)
            assert score == g(x[:-1],t) - g(x[:-1],t-x[-1])
            if k%2 or (k>=4 and x[-1]>=t):
                assert score == 0
            if k==2:
                assert score == x[0]
            if k==4:
                assert score == -2*max(0,min(x[0],t-x[-1]))
            vals.append(score)
            tested += 1
        print('shape length, min, max', k, min(vals), max(vals))
    assert g((18,29,34,51,58,125),Q(315,2)) < 0
    assert g((1,1,1,1,1,1),3)>0
    print('shapes', tested)


def prime_windows():
    ps = (233,1009,10007,100003,1000003)
    limit = 3*max(ps)+3
    spf = [0]*(limit+1)
    for d in range(2,isqrt(limit)+1):
        if spf[d]==0:
            for v in range(d*d,limit+1,d):
                if not spf[v]:
                    spf[v]=d
    for p in ps:
        assert not spf[p]
        N = 3*p+3
        counts = {}
        for i in range(21*N//100+1,(24*N+99)//100):
            if spf[i]:
                continue
            n = N-i
            a = n
            factors = []
            while a>1:
                q = spf[a] or a
                factors.append(q)
                a //= q
            k = len(factors)
            if k!=len(set(factors)):
                continue
            dmu=[(1,1)]
            for q in factors:
                dmu += [(d*q,-m) for d,m in dmu]
            # Exact rational exp(2F).
            e = prod((Q(n,d*d)**m for d,m in dmu if d*d<n),start=Q(1))
            assert e**(1-(-1)**k)==(n*n if k==1 else 1)
            if k>=4 and factors[-1]**2>=n:
                assert e==1
            if k==4:
                assert e<=1
            counts[k]=counts.get(k,0)+1
        print('p, squarefree counts by length',p,sorted(counts.items()))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    certificate()
    shapes()
    prime_windows()
