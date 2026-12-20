"""Adaptive least-factor windows for the fixed-height deficit. Exact arithmetic."""
from contextlib import redirect_stdout
from io import StringIO

with redirect_stdout(StringIO()):
    from residual_band_20261220 import (Q, C, L, PL, prefix, K0, cuts, gains, level,
                                       Y, lo, hi, mu, tau, up, fmt)

G = 18000
U = (G*Y.numerator)//Y.denominator
N = 14*G
B = 3000
assert B%3 == 0
assert __debug__


# Need lower enclosures at variable cutoffs for the upper cost, and
# upper enclosures for the reference share.
def profile(above):
    old = [0]*G + [C]*(N+1-G)
    total = [0]*(N+1)
    out = {}
    for m in range(2,7):
        new = [0]*(N+1)
        for i in range(m*G+1,N+1):
            r = i-G
            new[i]=new[i-1]+(up(old[r],r-1) if above else old[r-1]//r)
            total[i]+=new[i]
        old=new
        if m>=5:
            out[m]=total.copy()
    return out

low=profile(False)
high=profile(True)
Clo=sum(lo[2:7])
Chi=sum(hi[2:7])
Hhi=sum(hi[7:])
assert Q(low[6][U],C)==Clo and Q(high[6][U+1],C)==Chi


def d0(k,t):
    for right,line in zip(cuts[1:],gains):
        if t<=k*right:
            return level(k,t,line)
    raise AssertionError


def upperint(q):
    return up(q.numerator*C,q.denominator)


def lowerint(q):
    return q.numerator*C//q.denominator


def audit(k,j,s,b0=Q(".074")):
    # k is the largest height exponent, s the desired sieve parameter
    # before one prime is marked. A right endpoint level is used on each cell.
    assert s>3
    cost=share=0
    for i in range(2*B//3+1,B+1):
        d=d0(k,Q(i,B))
        y=min(1/b0,s/d)
        n=(G*y.numerator)//y.denominator
        m=up(G*y.numerator,y.denominator)
        if y<Y:
            assert 1<=y*d-1<=s-1
            removed=(prefix(L,PL,Y*d-1)-prefix(L,PL,y*d-1))/d
        else:
            removed=Q(0)
        assert n>7*G and m<=N
        cost+=upperint(Chi-removed)-low[j][n]
        # The last t-cell reaches 1. The upper cost overextends the reference,
        # and restores any undesired subtraction of the lower sieve there.
        if i==B:
            extra=tau*removed
            missing=tau*max(0,Clo-Q(high[j][m],C))
        share+=max(0,lowerint(Clo)-high[j][m])

    bound=Q(cost,C*B)+extra+(k-Q(1,2))*Hhi
    ratio=(Q(share,C*B)-missing)/(mu*Chi)
    max_b=d0(k,Q(2,3)+Q(1,B))/s
    direct=Q(".08146")-Q(cost,C*B)-extra
    print(k,j,s,b0,fmt(max_b,False),fmt(bound),fmt(ratio,False),fmt(direct,False))
    assert bound<Q(".078") and direct>Q(".00960")
    return ratio


cases=[
    (K0, '3.525', '3.571'),
    (Q('1.70'), '3.501', '3.55'),
    (Q('1.80'), '3.445', '3.502'),
    (Q('1.90'), '3.409', '3.471'),
    (Q(2), '3.372', '3.437')
]
for (k,s6,s5),r6,r5 in zip(cases,[1854,1774,1579,1406,1237],[1791,1712,1521,1349,1184]):
    assert audit(k,6,Q(s6))>Q(r6,10000)
    assert audit(k,5,Q(s5))>Q(r5,10000)

for (k,b0,s),r in zip([(K0,".081","4.046"), (Q("1.70"),".080","4.025"),
               (Q("1.80"),".078","3.965"), (Q("1.90"),".077","3.85"),
               (Q(2),".076","3.668")],[1473,1376,1152,1048,1010]):
    assert audit(k,5,Q(s),Q(b0))>Q(r,10000)
