"""Explicit tail certificate and central-score checks. Standard Python 3.9+."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import factorial, isqrt, prod


def certificate():
    # Archimedes' bounds and positive Taylor expansions, all rational.
    assert Q(223,71)>Q(314,100)
    assert Q(1414,1000)**2 < 2 < Q(1415,1000)**2
    assert Q(99,70)**2 > 2
    assert 2*(Q(1,3)+Q(1,81)+Q(1,1215)) > Q(693,1000)
    assert Q(3,2)-Q(99,70)==Q(3,35)
    C=Q(147,40)
    assert C*C>Q(27,2) # [3 sqrt(3/2)]^2
    A=Q(111,40)
    c=Q(61,200)
    assert Q(7,24)/Q(314,100)<c*c
    # Corrected V estimate: Taylor bound, then symmetric first negative lobe.
    assert 4-Q(16,36)==Q(32,9)>2 # Taylor lower counterexample, r=2
    B=Q(1,10)
    assert 4*B-Q(4,9)*B**3>2*B*B # marked counterexample, r=2
    Vsmall=4-Q(16,36)+Q(64,1800)
    assert Vsmall==Q(808,225)
    I=Q(2)/Q(314,100)*(Q(4,3)-Q(8,3)/Q(22,7)**2)
    assert Vsmall+Q(1415,1000)*I<Q(91,20)
    assert (1+Q(91,20))/2==A
    def exp_upper(x):
        assert 0<=x<31
        return (sum(x**i/factorial(i) for i in range(30))
                + x**30/factorial(30)/(1-x/31))
    assert exp_upper(Q(1))<3
    assert exp_upper(A)<Q(161,10)
    assert exp_upper(Q(3,2)*A/Q(1414,1000))<19
    # Unimodal lattice sum plus Stirling lower bound for m>=201.
    assert 2*Q(314,100)*201>35**2
    assert 2*Q(5,9)**201<Q(1,1000) # 2^(1-m) <= lambda^m/1000
    assert Q(943,1000)**2>Q(8,9)>Q(9,10)**2
    J=C*(Q(1,1000)+c*19*(1/(Q(3,2)*Q(693,1000))+Q(1,35)))
    assert J<Q(106,5)
    K=210; b=Q(K,10**80)
    high=8*Q(106,5)*9*Q(943,1000)*Q(8,9)**(K//2)
    assert high<Q(612584,10**8) # 0.00612584
    # Geometric split with sigma=3/35, not the weaker 1/12.
    assert Q(531,1000)**35>Q(1,2**32)
    assert Q(943,1000)**35>Q(1,8)
    assert Q(1000,469)+Q(1000,57)<20
    u=Q(234,10**9)
    assert u**35>(2*b)**3
    edge=8*C*(3*b+c*Q(161,10)*20*u)
    assert edge<Q(675646,10**9) # 0.000675646
    total=high+edge
    assert total<Q(6801480,10**9)<Q(69,10000)
    # Full Wakid reference tail beyond 210: use cot(v/2)<=2/v and pi<4.
    # |b_k|<=4^(k-2)/((k-1)!(k-1)); bound all k>=212 by geometric ratio.
    tail=2*Q(4**210,factorial(211)*211)
    assert tail<Q(1,10**6)
    assert Q(1,2)-total-tail>105*Q(469,100000)
    print("rational bounds: high, edge, total",float(high),float(edge),float(total))
    print("margin over 105*0.00469",float(Q(1,2)-total-tail-105*Q(469,100000)))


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
