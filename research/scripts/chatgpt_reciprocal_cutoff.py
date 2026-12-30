"""Finite checks for reciprocal cutoffs. Python 3.10+ and SymPy.
No finite instance is used to infer a uniform analytic error."""
from math import log, gcd, isqrt, fsum
from sympy import primerange, nextprime, sieve, isprime, factorint
from bisect import bisect_right, bisect_left

cases = [int(p) for p in primerange(5, 5001)] + [11549, 100003, 1000003, 2000003]
Nmax = 3*max(cases)+3
pr = [int(i) for i in primerange(2, Nmax//4+1)]
last = 4*isqrt(Nmax)+100
mob = [0]+list(sieve.mobiusrange(1,last))
phi = [0]+list(sieve.totientrange(1,last))

def local(n, K, ds, mn):
    # Return the squarefree ordinary sum, the signed sum and the prime term.
    first = fsum(t*log(n/(K*d)) for d,t in ds if d*K<=n) if mn else 0.
    second = mn*fsum(t*log(K/d) for d,t in ds if d<=K)
    goal = log(n) if isprime(n) else 0.
    assert abs(first-second-goal)<1.e-9
    return first,second,goal

def data(n):
    factors = factorint(n)
    mn = 0 if max(factors.values())>1 else (-1)**len(factors)
    ds = [(1,1)]
    for q in factors:
        ds += [(int(q)*d,-v) for d,v in ds]
    return ds,mn

def check(p):
    N = 3*p+3
    r = 5
    while N%r==0:
        r = int(nextprime(r))
    # Toy endpoints only. Asymptotic log powers are not used.
    K = 2**(isqrt(N).bit_length()+1)
    cut = K//4
    assert r<=K<last
    A = [0.]*(K+1)
    U = T = G = cap = 0.
    for i in pr[bisect_right(pr,21*N//100):bisect_left(pr,(24*N+99)//100)]:
        t = (100*i-21*N)/(3*N)
        a = log(i)*30*t*t*(1-t)**2
        n = N-i
        ds,mn = data(n)
        u,s,g = local(n,K,ds,mn)
        U += a*u
        T += a*s
        G += a*g
        if n%r==0 and mn: cap += a
        for d,_ in ds:
            if d<=K: A[d] += mn*a
    C = log(K)
    total = lo = hi = Z = cum = W = 0.
    b = 1
    while b<K:
        peak = partial = 0.
        for d in range(b+1,2*b+1):
            if gcd(d,N)!=1: continue
            C += mob[d]*log(K/d)/phi[d]
            x = mob[d]*(A[d]-A[1]/phi[d])
            total += x*log(K/d)
            partial += x
            cum += x
            Z = max(Z,abs(cum))
            peak = max(peak,partial)
            if d==r: assert abs(partial-(A[1]/(r-1)-A[r]))<1.e-8
        W += peak*log(K/b)
        if b<cut: lo = max(lo,peak)
        else: hi = max(hi,peak)
        b *= 2
    tol = 1.e-7
    assert abs(G-(U-T))<tol and abs(T-total-A[1]*C)<tol
    assert total<=W+tol and abs(total)<=log(K)*Z+tol
    assert max(lo,hi)+tol>=A[1]/(r-1)-cap
    assert W<=sum(log(K/(2**j))*(lo if 2**j<cut else hi)
                  for j in range(K.bit_length()-1))+tol
    return N,r,K,G,lo,hi,Z

def run():
    tests = 0
    for n in range(2,10001):
        ds,mn = data(n)
        for K in (1,isqrt(n),isqrt(n)+1,n,2*n):
            local(n,K,ds,mn)
            tests += 1
    print("identity checks", tests)
    # Dropping squarefree restriction is invalid.
    assert fsum(s*log(9/(4*d)) for d,s in data(9)[0] if d*4<=9)>0
    count = empty = 0
    for p in cases:
        assert isprime(p)
        N,r,K,G,lo,hi,Z = check(p)
        count += 1
        empty += int(G==0)
        if p in (233,1049,11549,100003,1000003,2000003):
            print(p,N,r,K,*(round(v,5) for v in (G,lo,hi,Z)))
    print("labels, empty", count,empty)

if __name__=="__main__":
    run()
