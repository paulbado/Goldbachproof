"""Exact finite diagnostics for the one-sided replacement. Python 3, no packages."""
from fractions import Fraction as F
from math import gcd, isqrt, log, prod
from bisect import bisect_right

if not __debug__:
    raise RuntimeError('enable assertions')


def sieve(n):
    flag=bytearray([1])*(n+1)
    flag[:2]=bytes(2)
    for p in range(2,isqrt(n)+1):
        if flag[p]:
            flag[p*p::p]=bytes((n-p*p)//p+1)
    return flag


def lam(n):
    s=1
    for p in range(2,isqrt(n)+1):
        while n%p==0:
            n//=p
            s=-s
    return s if n==1 else -s


def check_parity():
    R=14  # diagnostic cutoff
    U=1200
    primes=[p for p,b in enumerate(sieve(R-1)) if b]
    W=prod(primes)
    rho=prod(F(p,p-1) for p in primes)
    flag=sieve(2*U)
    Q=range(U//2+1,U+1)
    L={q:lam(q) for q in range(1,2*U+1)}
    tested=0
    for target in range(3*U,3*U+400,2):
        valid=[q for q in Q if flag[q] and gcd(target-q,W)==1]
        assert valid
        assert sum(1+L[q] for q in valid)==0
        assert sum(1-L[q] for q in valid)==2*len(valid)
        assert all(1+L[q]==0 for q in range(2,2*U+1) if flag[q])
        # Independent exact check of the factor after sifting in r
        S=prod((F(p,p-1) if target%p==0 else 1-F(1,(p-1)**2)) for p in primes)
        assert rho*rho*sum(gcd(a*(target-a),W)==1 for a in range(W))==W*S
        tested+=1
    print('parity targets',tested)
    # Direct reduction for non-unit classes and all partial endpoints
    for d in range(1,41):
        for a in range(d):
            g=gcd(a,d)
            lhs=rhs=0
            for q in range(1,2*U+1):
                if q%d==a:
                    lhs+=L[q]
                if not q%g and (q//g)%(d//g)==a//g:
                    rhs+=lam(g)*lam(q//g)
                assert lhs==rhs
    print('nonunit reductions',sum(range(1,41)))


def check_windows():
    U=4096
    flag=sieve(4*U*U)
    primes=[i for i in range(U//2+1,U+1) if flag[i]]
    for M in [2*U,3*U,2**20,2**21+300,2**22]:
        Y=256
        vals=[(sum(flag[N-q] for q in primes),N)
              for N in range(M+2,M+Y+1,2)]
        print('M,min,N attaining min,zeros',M,*min(vals),sum(c==0 for c,N in vals))
    # Search for finite failures of the exact rank-relative window.
    ps=[p for p in range(3,30001,2) if flag[p]]
    fail=[]
    seen=set()
    total=0
    for p,P in zip(ps,ps[1:]):
        for N in range(3*p+3,3*P+3,2):
            assert N not in seen
            seen.add(N)
            total+=1
            ok=any(flag[N-q] for q in ps[bisect_right(ps,p//2):bisect_right(ps,p)])
            if not ok:
                fail.append((p,P,N))
    print('gap cases, misses, all failures',total,len(fail),fail)
    assert fail==[(3,5,12),(7,11,32),(13,17,46),(19,23,68)]
    assert len(seen)==3*(ps[-1]-ps[0])//2
    # Check the identity behind the moving sums (real test weights).
    U=500
    M=U*U
    Y=41
    aa=lambda q: (q%9)-4
    bb=lambda r: int(flag[r])
    for i in range(1,Y+1):
        original=sum(aa(q)*bb(M+i-q) for q in range(U//2+1,U+1))
        sliding=sum(sum(aa(x+j)*bb(M-x+i-j) for j in range(1,Y+1))
                    for x in range(U//2,U))
        assert abs(sliding-Y*original)<=4*Y*(Y-1)
    print('sliding tests',Y)


if __name__=='__main__':
    check_parity()
    check_windows()
