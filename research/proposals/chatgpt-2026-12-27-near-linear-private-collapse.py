"""Exact finite checks of the private-owner reduction and harmonic Euler bound.
The analytic sieve/PNT asymptotics and existence of Linnik primes are NOT tested here.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import gcd, log, prod, isqrt
from functools import lru_cache
from sympy import isprime, nextprime  # only for the finite large primorial examples

LIMIT = 10000
spf = list(range(LIMIT + 1))
for q in range(2, isqrt(LIMIT) + 1):
    if spf[q] == q:
        for n in range(q*q, LIMIT+1, q):
            if spf[n] == n:
                spf[n] = q
primes = [n for n in range(2,LIMIT+1) if spf[n]==n]
pset = set(primes)

@lru_cache(None)
def factor(n):
    out={}
    while n>1:
        q=spf[n]
        out[q]=out.get(q,0)+1
        n//=q
    return out

def h(n):
    return prod((F(q-1,q-2) for q in factor(n) if q>2), start=F(1))

def owners(P,N):
    rows=[i for i in primes if 3<=i<=P]
    bybase=defaultdict(list)
    for i in rows:
        for q,a in factor(N-i).items():
            bybase[q].append((a,i))
    bp=set()
    for q,v in bybase.items():
        hi=max(a for a,i in v)
        candidates=[i for a,i in v if a==hi]
        if len(candidates)==1:
            bp.add(candidates[0])
    return rows,bp

def check():
    cases=rows_checked=prefix_checks=0
    max_fraction=0.
    for P in (q for q in primes if 5<=q<=251):
        L=log(P); z=P/L
        small=sum(q<=z for q in primes)
        for N in range(P+1,4*P+5,2):
            X=int(N*L/P)
            rows,B=owners(P,N)
            big={i for i in rows if any(q>z for q in factor(N-i))}
            exceptional={i for i in rows if N%i==0}
            # All small-base private owners use distinct primes.
            assert len(B-big)<=small
            # Directly compute the switched prime-pair coverage.
            selected=set()
            for k in range(1,X+1,2):
                if gcd(k,N)!=1: continue
                for r in primes:
                    if r<=z: continue
                    if k*r>N-3: break
                    i=N-k*r
                    if 3<=i<=P and i in pset:
                        selected.add(i)
            assert big-exceptional<=selected<=big
            assert len(B)<=small+len(selected)+len(exceptional)
            # 2*C2 is a common positive factor and cancels from the exact inequality.
            H=h(N)*sum((h(k)/k for k in range(1,X+1,2) if gcd(k,N)==1), F(0))
            RHS=prod((F(q-1,q-2) for q in primes if 2<q<=X),start=F(1))
            RHS*=prod((F(q-1,q-2) for q in factor(N) if q>X and q>2),start=F(1))
            assert H<=RHS
            prefix_checks+=1;cases+=1;rows_checked+=len(rows)
            max_fraction=max(max_fraction,len(B)/len(rows))
    print("height/rank cases, checked rows, exact harmonic bounds:",cases,rows_checked,prefix_checks)
    window=window_rows=0
    for p in (q for q in primes if 3<=q<=1000):
        P=int(nextprime(p))
        for N in range(3*p+3,3*P+3,2):
            rows,B=owners(P,N)
            assert all(all(q<P for q in factor(N-i)) for i in rows if N-i not in pset)
            bad=all(N-i not in pset and all(q<P for q in factor(N-i)) for i in rows)
            assert bad==all(N-i not in pset for i in rows)
            window+=1;window_rows+=len(rows)
        N=3*p+3
        assert N%p==3%p and (N-3)%p==0
        assert all(3<=q<=p<P for q in primes if 3<=q<P)
    print("gap-window cases, checked rows:",window,window_rows)
    # Exact rational safe upper proxy e^gamma < 1.79.
    delta=F(3,50)
    assert 8*F(179,100)*delta/(1-delta)**2 < F(973,1000)
    print("Wall I normalized coefficient upper proxy:",float(8*F(179,100)*delta/(1-delta)**2))
    # Illustrate the actual special-family primorial progression.
    for y in (5,7,11,13,17,19,23,29):
        Q=prod(q for q in primes if q<=y)
        k=1
        while not isprime(k*Q-1):
            k+=1
        p=k*Q-1
        P=int(nextprime(p));N=3*p+3
        assert N%Q==0 and p<P and N-3==3*p
        print("primorial y,p,P,multiplier,X/y:",y,p,P,k,(N*log(P)/P)/y)

if __name__=="__main__":
    check()
