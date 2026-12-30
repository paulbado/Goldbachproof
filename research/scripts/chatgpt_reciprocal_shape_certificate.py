"""Integer certificate of the two-prime covering proportion."""
from itertools import accumulate
from fractions import Fraction as Q
J = 200000
D = 10**16
a, b = J//1000, 49*J//1000
lo = list(accumulate((D//(i+1) for i in range(J//10)), initial=0))
hi = list(accumulate(((D+i-1)//i if i else 0 for i in range(J//10)), initial=0))
tl = tu = u = v = 0
for i in range(a,b):
    j0, j1 = J//10-i+1, (J//2-3*(i+1)-5)//5
    assert 0 < i < j0 < j1 <= J//10
    assert i+j0 >= J//10+1 and 5*j1+3*(i+1) <= J//2-5
    f = hi[j1]-hi[j0]
    tl += (lo[i+1]-lo[i])*(lo[j1]-lo[j0])
    tu += (hi[i+1]-hi[i])*f
    u += (hi[i+1]-hi[i])*f*f
for j in range(J//10-b,J//10):
    i0 = max(a,J//10-j+1)
    i1 = min(b,(J//2-5*(j+1)-5)//3)
    v += (hi[j+1]-hi[j])*max(0,hi[i1]-hi[i0])**2
t0,t1,u1,v1 = Q(tl,D**2),Q(tu,D**2),Q(u,D**3),Q(v,D**3)
lb = t0-(t1**2+u1+v1)/2
print(*(round(float(x),10) for x in (t0,t1,u1,v1,lb)))
assert lb>Q(14,100)

# Finite diagnostics only. Small toy cutoffs cannot reproduce the
# polylogarithmic asymptotics or positive-density claim at large N.
from sympy import totient, sieve, primerange, factorint, divisors
from math import isqrt, gcd, log, prod, lcm, fsum
from bisect import bisect_left, bisect_right
cases = [int(p) for p in primerange(5,5001)] + [11549,100003,1000003,2000003]
top = 3*max(cases)+3
pr = list(primerange(2,top//4+1))
limit = 6*isqrt(top)+20
mob = [0]+list(sieve.mobiusrange(1,limit))
phi = [0]+list(sieve.totientrange(1,limit))
def check(p):
    N = 3*p+3
    K = max(1,isqrt(N)//2)
    R = N//K
    assert R < limit
    total = [0.]*(R+1)
    gold = twist = 0.
    for i in pr[bisect_right(pr,21*N//100):bisect_left(pr,(24*N+99)//100)]:
        n = N-i
        factors = factorint(n)
        if max(factors.values())>1:
            continue
        sign = (-1)**len(factors)
        t = (100*i-21*N)/(3*N)
        a_i = 30*t*t*(1-t)**2*log(i)
        if len(factors)==1:
            gold += a_i*log(n)
        for d in divisors(n):
            if d<=K:
                twist += a_i*sign*mob[d]*log(K/d)
            if K*d<=n:
                total[d] += a_i*log(n/(K*d))
    assert abs(fsum(mob[m]*total[m] for m in range(1,R+1))-twist-gold)<1.e-6
    return gold, fsum(mob[m]*total[m] for m in range(K+1,R+1))

def local_checks():
    count = 0
    for N in range(6,90,2):
        for m in range(1,60):
            if not mob[m] or gcd(N,m)>1: continue
            primes = [q for q in (2,3,5,7,11,13) if N%q]
            # At untested primes of m the density is still 1/(q-1).
            value = sum(Q((-1)**mask.bit_count(),int(totient(lcm(m,prod(
                q*q for j,q in enumerate(primes) if (mask>>j)&1)))))
                for mask in range(2**len(primes)))
            expected = Q(1,phi[m])*prod(Q(q-1,q) if m%q==0
                       else 1-Q(1,q*(q-1)) for q in primes)
            assert value==expected
            count+=1
    return count

print("local checks",local_checks())
pos = neg = empty = 0
for p in cases:
    gold,raw = check(p)
    pos += raw>1.e-8
    neg += raw< -1.e-8
    empty += gold==0
    if p in (233,1049,11549,100003,1000003,2000003):
        print(p,3*p+3,round(gold,5),round(raw,5))
print("labels, empty, positive, negative",len(cases),empty,pos,neg)
