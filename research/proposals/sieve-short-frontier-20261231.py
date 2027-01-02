"""Rational certificate for coupled singleton/triple/low-double short frontiers."""
from fractions import Fraction as Q
from math import factorial, log, ceil, prod

K0,K1=Q(5,3),Q('1.67')
ks=Q(11,200)
def logbd(x,n=20):
    if x<1:
        lo,hi=logbd(1/x,n)
        return -hi,-lo
    z=(x-1)/(x+1)
    lo=2*sum((z**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0))
    return lo,lo+2*z**(2*n+1)/(Q(2*n+1)*(1-z*z))
def expneg(x,n=12):
    assert 0<=x<=1 and n%2==0
    hi=sum(((-x)**j/factorial(j) for j in range(n+1)),Q(0))
    return hi+(-x)**(n+1)/factorial(n+1),hi
def Uhi(b):
    return 2*(b*logbd(2*b)[1]+(1-b)*logbd(2*(1-b))[1])
def upper(K,b,s0,a0,c0):
    alpha=2*ks*a0
    d=s0-1
    assert 0<=a0<=1 and 0<=c0<=1 and 0<d and s0<2*b and K<3*b and b<1
    R=(d+alpha)/(2*b-s0)
    C=K-1+alpha-R*(3*b-K)
    elo,ehi=expneg(c0/2)
    glo=c0/2-1+elo
    dlo=(1-ehi)/2
    dhi=(1-elo)/2
    return R*Uhi(b)+(1+R)*(c0*dhi-glo)+max(Q(0),C-(1+R)*dlo)-alpha+ks*a0*a0

# Columns: kappa, b(K0), a0(K0), c0(K0), b(K1), a0(K1), c0(K1), claimed lower.
data=[
('.001','.625796','.477528','.192577','.628963','.474367','.194527','.0162'),
('.005','.630479','.470026','.186764','.633753','.469738','.188292','.0136'),
('.01','.636549','.464107','.179050','.639796','.460292','.180550','.0099'),
('.015','.642741','.456732','.171174','.646031','.452627','.172400','.0058'),
('.02','.649080','.449344','.162945','.652406','.444838','.163897','.0013')]
n=100
for row in data:
    kap,b0,a00,c00,b1,a01,c01,claim=map(Q,row)
    bounds=[]
    for j in range(n):
        lo=K0+(K1-K0)*j/n
        hi=K0+(K1-K0)*(j+1)/n
        b,a0,c0=[x+(y-x)*Q(j+1,n) for x,y in zip((b0,a00,c00),(b1,a01,c01))]
        s0=hi-Q('.5')+kap
        d=s0-1
        bound=(lo-Q('1.5')-upper(hi,b,s0,a0,c0))/(1+2*ks*a0/d)
        bounds.append(bound)
    worst=min(bounds)
    print('kappa',float(kap),'lower',float(worst),'claimed',float(claim),'slack',float(worst-claim))
    assert worst>claim
assert Q('.0162')/Q('.67')>Q('.02417')
assert Q('1.67')/Q('.67')*Q('.0162')>Q('.04037')

# Individual rows: verify geometric support and class/debit identities over real primes.
# No claim that the asymptotic upper bounds hold at finite P.
def primes(n):
    sieve=bytearray(b'\1')*(n+1);sieve[:2]=b'\0\0'
    for p in range(2,int(n**.5)+1):
        if sieve[p]:sieve[p*p:n+1:p]=b'\0'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if sieve[p]]
checked=triples=low=short=0
for P in (101,503,1009,2003,5003):
    ps=primes(P)
    hh=[q for q in ps if q*q>P]
    N0=2*ceil(P**(5/3)/2)
    for N in range(N0,N0+200,2):
        K=log(N,P)
        if K>1.67:continue
        for ell in ps[1:]:
            qs=[q for q in hh if (N-ell)%q==0]
            ts=[log(q,P) for q in qs];s=sum(ts)
            v=(N-ell)//prod(qs)
            assert len(qs)<=3
            assert v*prod(qs)==N-ell
            for kap,b0,*_ in data:
                b=float(b0);s0=K-.5+float(kap);d=s0-1
                assert 2*b>s0
                debit=sum(max(0,b-t) for t in ts)
                if len(qs)==3:
                    triples+=1
                    assert debit+1e-12>=3*b-K+log(v,P)
                elif len(qs)==2 and s<=s0:
                    low+=1
                    assert debit+1e-12>=2*b-1-(s-1)
                    assert s-1<=d+1e-12
                elif len(qs)==2:
                    short+=1
                    assert s-1>=d-1e-12
                    assert v<P**(.5-float(kap))
                checked+=1
print('finite row/threshold checks',checked,'triple',triples,'low-double',low,'short-double',short)
