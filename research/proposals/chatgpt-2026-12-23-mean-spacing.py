"""Python 3, standard library. No -O. Analytic inputs are not tested here."""
from fractions import Fraction as F
from collections import Counter,defaultdict
from math import gcd,isqrt,log,ceil
from random import Random
assert __debug__
rng=Random(231296)
def upper(x):
    assert x>=1
    y=(x-1)/(x+1)
    return 2*sum(y**i/i for i in range(1,16,2))+2*y**17/(17*(1-y*y))
k0,k1,km=F(5,3),F(7,4),F('1.71')
a,b,e=F('.7544'),F('.982'),F('.0002')
r=F('.509')
local=a+6*upper((2+r-a-3*e)/(2+r-b-3*e))+4*upper((2-b-2*e)/(1-2*e))
assert local<F('1.65972') and local<k0*F('.9965')
for R,l,t0 in [(r,a,b),(F('.389'),F('.7994'),F('.8888'))]:
    for t in [l,t0,F(1)]:
        z=min((2+R-t)/3,(2-t)/2)-e if R==r else min(F('.5'),1+R-t-e)
        assert k1-1<t and 0<z<t and t+z<min(k0,1+R)
        assert t+2*z<2 and t+3*z<2+R
m=F('.599')
a=(1+m)/2-F('.0001')
dense=a+4*(F('.8888')-a)+2*upper(F('.5')/F('.3888'))
assert dense<F('1.66022') and dense<k0*F('.9975')
for low,high,cut,ds in [(k0,km,['.21','.32','.599'],[2,1]),
                        (km,k1,['.21','.234','.35','.599'],[3,2,1])]:
    for K in [low,high]:
        z=(2-K+m)/2-e
        sparse=a+2*(1-a)/z
        assert sparse<F('.9973')*K
        print('K, local, dense, sparse',K,float(local),float(dense),float(sparse))
        for i,d in enumerate(ds):
            for c in map(F,cut[i:i+2]):
                loss=max(c/(2*d),c+z+1-K)
                assert d*c<K-1 and loss<c and z+K-c+loss<2
                assert z<m and z+1<K and 2*z<2-K+m
# Exact counting on the rational circle. Test the discrete neighborhood bound
# independently for each d. Use n0 as X so derivative >= A/(4Q) on [Q,2Q].
pairs=squares=cases=0
for Q in [13,29,51,98,211,503]:
    for _ in range(40):
        U=rng.randint(1,Q//2)
        P=rng.randint(max(Q,U*U),Q*Q)
        X=rng.randint(U*Q,P*Q)
        J=ceil(F(U*Q,P))*rng.randint(1,4)
        for b in range(U,2*U):
            C=Counter((q%b,(X*J//(b*q))%J) for q in range(Q+1,2*Q+1))
            S=sum(v*v for v in C.values())
            exact=Q
            for d in range(1,(Q-1)//b+1):
                same=close=0
                for q in range(Q+1,2*Q+1-b*d):
                    q2=q+b*d
                    den=q*q2
                    rem=X*d%den
                    same+=(X*J//(b*q))%J==(X*J//(b*q2))%J
                    close+=J*min(rem,den-rem)<=den
                A=F(X*d,Q*Q)
                assert same<=close<=(3+A)*(1+8*Q/(J*A))
                exact+=2*same
                pairs+=close
            assert S==exact
            squares+=S
            cases+=1
print('spacing cases, ordered square, close positive pairs',cases,squares,pairs)
# Exhaust all even heights on a finite selection. Odd prime labels only.
for P in [29,53,89,151,211,401,601]:
    lo=int(P**(5/3))//2*2+2
    hi=int(P**1.75)//2*2
    assert (lo-2)**3<P**5<=lo**3 and hi**4<=P**7<(hi+2)**4
    prime=bytearray([1])*(hi+1)
    prime[:2]=bytes(2)
    for p in range(2,isqrt(hi)+1):
        if prime[p]: prime[p*p::p]=bytes((hi-p*p)//p+1)
    assert prime[P]
    big=bytearray(hi+1)
    for p in range(P+1,hi+1):
        if prime[p]:big[p::p]=bytes([1])*(hi//p)
    labels=[j for j in range(3,P+1,2) if prime[j]]
    V=[sum(big[n-j] for j in labels) for n in range(lo,hi+1,2)]
    M=ceil(P**.599)
    R=ceil(P**.509)
    global_mean=sum(sorted(V)[:M])/M
    local_mean=min(sum(sorted(V[j:j+P+1])[:R])/R for j in range(max(1,len(V)-P)))
    assert global_mean*log(P)/P>.0025 and local_mean*log(P)/P>.0035
    print('P, heights, scaled worst global/local means',P,len(V),
          global_mean*log(P)/P,local_mean*log(P)/P)
