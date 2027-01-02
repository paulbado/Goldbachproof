"""Exact rational certificates and finite diagnostics for wallii adaptive wedges.
No infinite statement is inferred from finite arithmetic tests.
"""
from fractions import Fraction as F
from math import ceil, factorial, gcd, isqrt
from random import Random
from sympy import factorint, primerange


def log_upper(r):
    z = (r - 1) / (r + 1)
    assert 0 < z < 1
    return 2 * sum(z**(2*k+1)/F(2*k+1) for k in range(16)) + 2*z**33/(33*(1-z*z))


def primitive_upper(c, b):
    a = F(1, 2)
    assert a < b < c
    r = b*(c-a)/(a*(c-b))
    return log_upper(r)/c**2 + (1/(c-b)-1/(c-a))/c


def quadrature(beta, n=128):
    step = beta/n
    U = F(0)
    for j in range(n):
        c = 1-(j+1)*step
        b = (F(5, 3)-j*step)/2
        U += F(ceil(primitive_upper(c,b)*10**12), 10**12)
    return U*step*8


b1, b2 = F(27, 5000), F(11, 2000)
for beta, reported, upper in [
    (b1, F(19595208021992541,80000000000000000), F(24495,100000)),
    (b2, F(7984829387534791,32000000000000000), F(24953,100000)),
]:
    u = quadrature(beta)
    assert u == reported and u < upper
    derivative = 16*beta/(((F(5,3)-beta)/2)*(2-F(42,25)-beta)**2)
    assert derivative < 1/(2*(F(42,25)-1)**2)
    print('beta', beta, 'B upper', u, float(u), 'derivative upper', float(derivative))
assert F(1,4)-quadrature(b1) > F(5,1000)
assert F(1,4)-quadrature(b2) > F(4,10000)
ell = F(6932,10000)
assert sum(ell**k/factorial(k) for k in range(11)) > 2
assert 1/(16*ell**2) > F(13,100)
assert 4*F(5,1000)**3/ell**2 > F(1,10**6)
assert 4*F(4,10000)**3/ell**2 > F(5,10**10)
print('rational constants passed')


def check_harmonic():
    cases = 0
    for N in [2, 6, 30, 210, 2310, 30030, 1002, 404040, 948864]:
        for b in range(1,301):
            primes = list(factorint(b))
            # ratio c_N/c_Nb; exact since common infinite product cancels
            lhs = F(1)
            if gcd(b,N)!=1:
                lhs = F(0)
            else:
                for p in primes:
                    p = int(p)
                    lhs *= F(p-1,p-2)
            rhs= F(1)
            for p in primes:
                p = int(p)
                rhs *= (0 if N%p==0 else 1+F(1,p-2))
            assert lhs == rhs
            cases += 1
    print('harmonic ratio local identity:',cases,'cases')


def check_actual():
    rng=Random(1102)
    heights=centers=triples=loccenters=sets=0
    for P in [101, 251, 503, 1009, 2003, 4001]:
        I=list(map(int,primerange(3,P+1)))
        # integer lower/upper from power comparisons (exact band)
        low=ceil(P**(5/3))
        while low**3<P**5: low+=1
        while (low-1)**3>=P**5: low-=1
        high=int(P**(42/25))
        while high**25>P**42: high-=1
        while (high+1)**25<=P**42: high+=1
        lo=(low+1)//2; hi=high//2
        for N in [2*rng.randint(lo,hi) for _ in range(25)]:
            heights+=1
            pfs={i: {int(q):int(a) for q,a in factorint(N-i).items()} for i in I}
            owners={}
            powercounts={}
            for i,ps in pfs.items():
                for q,a in ps.items():
                    t=1
                    for _ in range(a):
                        t*=q
                        powercounts[t]=powercounts.get(t,0)+1
                    if q<P and 2*q*q>P:
                        owners.setdefault(q,set()).add(i)
            for R in [1,2,3]:
                for beta in [F(0),b1,b2]:
                    chosen=[]
                    for i in I:
                        # genuine full robustness for every maximal power
                        if not all(powercounts[q**a]-1>=R for q,a in pfs[i].items()):
                            continue
                        hs=sorted(q for q in pfs[i] if q in owners)
                        # pick admissible pair with residual > P^beta
                        for idx,q in enumerate(hs):
                            valid=False
                            for r in hs[idx+1:]:
                                b=(N-i)//(q*r)
                                if b**beta.denominator<=P**beta.numerator:
                                    continue
                                chosen.append((i,q,r,b));valid=True;break
                            if valid: break
                    if not chosen: continue
                    sets+=1
                    weight=F(0);S=F(0);used=set();C3=0
                    for i,q,r,b in chosen:
                        J=owners[q]-{i};K=owners[r]-{i}
                        assert J.isdisjoint(K)
                        n,k=len(J),len(K)
                        assert n>=R and k>=R and q*r*b==N-i
                        assert 2*q*r>P and q*r<=N
                        used.update([q,r]);C3+=n*k
                        x=q*n;y=r*k
                        s=F(1,x)+F(1,y)
                        assert x*y*s*s>=4
                        weight+=x*y;S+=s
                    h=len(chosen)
                    assert S<=(1+F(1,R))*sum(F(1,q) for q in used)
                    assert weight*S*S>=4*h**3
                    assert C3*N>=weight   # unlocalized qr≤N exact transfer
                    assert (C3*N)**beta.denominator>=weight**beta.denominator*P**beta.numerator
                    assert len({i for i,q,r,b in chosen})==h
                    centers+=h;triples+=C3
                    if beta: loccenters+=h
    print('heights',heights,'nonempty center cohorts',sets,
          'centers',centers,'localized center selections',loccenters,
          'ordered distinct witness pairs across tests',triples)

if __name__ == '__main__':
    check_harmonic()
    check_actual()

# Constants for the separate ordinary-height obstruction (Section 6).
u=F(4,51)
assert u-u*u/2>F(75,1000) and u<F(8,100)
assert F(75,1000)**2/2-F(8,100)**3/3>F(26,10000)
assert 3*F(55,100)<F(5,3) and 4*F(51,100)>F(42,25)
assert F(5,3)-2*F(51,100)<F(66,100)
assert F(5,3)-2*F(55,100)>F(55,100)
assert F(4,10)+F(55,100)<1
print('ordinary-height obstruction exact constants verified')
