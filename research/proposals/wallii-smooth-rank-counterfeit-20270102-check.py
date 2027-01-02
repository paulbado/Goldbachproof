"""Exact diagnostics for the smooth two-witness rank-cut construction.

At moderate P use R_test=floor((floor(P^(17/25))-1)/4), instead
of asymptotic R=P^(17/25)/8, so the actual height band is nonempty.
No test is an estimate for actual BadFamily.
"""
from collections import Counter, defaultdict
from math import gcd, isqrt, prod
from sympy import prevprime, primerange, isprime, integer_nthroot, factorint


def floorpow(P, a, b):
    return int(integer_nthroot(P**a, b)[0])


def ceilpow(P, a, b):
    c = floorpow(P, a, b)
    return c if c**b == P**a else c + 1


def primitive_direction(p, r, R):
    D = isqrt(p*p//R)
    if D*D*R < p*p:
        D += 1
    assert 1 <= D < p
    for d in range(1, D+1):
        e = r*d % p
        if 2*e > p:
            e -= p
        if e and abs(e)*D <= p:
            g = gcd(d, abs(e))
            d, e = d//g, e//g
            assert gcd(d, abs(e)) == 1
            assert (e-r*d) % p == 0 and abs(e)**2 <= R
            return d, e
    raise AssertionError("Dirichlet vector missing")


def lattice_rect(P,p,r,R):
    rinv = pow(r,-1,p)
    S = set()
    for j in range(R//2+1,R+1):
        b = (j-3)*rinv % p
        b += p*((P-b+p-1)//p)
        if b <= 2*p:
            assert (j-r*b-3)%p==0 and P<=b<=2*p
            S.add((b,j))
    d,e=primitive_direction(p,r,R)
    starts=[(b,j) for b,j in S if (b-d,j-e) not in S]
    assert len(starts)<=d+abs(e)+2
    # Chain count by progressions of determinant, avoiding the boundary loss.
    keys=[d*j-e*b for b,j in starts]
    assert all((k-3*d)%p==0 for k in keys)
    assert len(set(keys))==len(starts)
    assert not keys or max(keys)-min(keys)<=d*R+abs(e)*p
    assert (len(starts)-1)*p<=d*R+abs(e)*p
    assert len(starts)<=2*isqrt(R)+4
    assert len(S)<=R
    union=set(); nprime=0; ndzero=0
    for b,j in starts:
        K=d*j-e*b
        assert abs(d*e*K)<=P**5
        x,y=b,j
        while (x,y) in S:
            assert (x,y) not in union
            union.add((x,y))
            both=isprime(x) and isprime(y)
            nprime+=both
            if K==0:
                ndzero+=1
                assert not both
            x+=d; y+=e
    assert union==S
    return nprime,len(starts),len(S),ndzero


totals=Counter()
for P in [1009,5003,10007,50021,100003,200003]:
    assert isprime(P)
    p=int(prevprime(P)); R=(floorpow(P,17,25)-1)//4
    assert p>P//2 and 2*R<p
    x0,x1=ceilpow(P,5,3),floorpow(P,42,25)
    js=list(primerange(R//2+1,R+1)); rs=list(primerange(R+1,2*R+1))
    assert all(j>3 for j in js)
    witnesses=defaultdict(set); byh=Counter(); badb=0; examples={}
    for r in rs:
        pinv=pow(p,-1,r)
        nprime,nchains,npts,ndzero=lattice_rect(P,p,r,R)
        totals['lattice_points']+=npts; totals['chains']+=nchains
        totals['zero_determinant_points']+=ndzero
        nbad=0
        seenh=set()
        for j in js:
            h=(3-j)*pinv % r
            if h%2==0:
                h+=r
            assert 1<=h<2*r and h not in seenh
            seenh.add(h)
            N=p*h+j
            assert N%2==0 and (N-3)%r==0 and N<=x1
            if N<x0:
                continue
            b=(N-3)//r
            assert b%2==1 and 1<b<2*p and 1<h<P
            assert (p-j)*(h+2)>=p+3 and j<=r<p<P
            if b>=P and isprime(b):
                badb+=1; nbad+=1; continue
            # Composite odd b<2P has every prime factor<P.
            witnesses[N].add(r); examples[N]=(j,h,r,b)
        assert nbad<=nprime
    for N,rr in witnesses.items():
        j,h,r,b=examples[N]
        assert (N-3)%prod(rr)==0
        if R**3>x1:
            assert len(rr)<=2
        byh[h]+=1
    for N,(j,h,r,b) in list(examples.items())[:10]:
        assert max(factorint(N-3))<P and max(factorint(N-j))<P
        assert not isprime(N-3) and not isprime(N-j)
        for q in primerange(3,P):
            if q<j:
                assert q<=r and (N-3)%r==0
            else:
                assert q<=p and (N-j)%p==0
        for i in primerange(3,min(P+1,1000)):
            ni=N-i
            if isprime(ni) or max(factorint(ni))>=P:
                totals['explicit_not_BadFamily_samples']+=1
                if 'badrow_example' not in totals:
                    # Print an explicit non-BadFamily with both witness rows smooth.
                    print('two smooth witnesses but fails row',P,N,j,h,r,b,
                          'row',i,'factors',factorint(ni))
                    totals['badrow_example']=1
                break
    totals['heights']+=len(witnesses)
    totals['smooth_pairs']+=sum(map(len,witnesses.values()))
    totals['discarded_prime_b']+=badb
    print('P',P,'p',p,'R_test',R,'heights',len(witnesses),
          'smooth_pairs',sum(map(len,witnesses.values())),
          'max_per_fiber',max(byh.values(),default=0),
          'discarded_prime_b',badb)
print(dict(totals))
