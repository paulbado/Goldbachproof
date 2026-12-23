"""Exact checks of the two budgets, arc occupancy and finite sparse samples."""
from fractions import Fraction as R
from random import Random
from math import isqrt, gcd, log, pi, ceil
from cmath import exp
from collections import Counter
assert __debug__
h=R(329,1000)
def log_upper(t):
    z=(t-1)/(t+1)
    assert 0<=z<1
    n=24
    return 2*(sum(z**(2*i+1)/(2*i+1) for i in range(n))+z**(2*n+1)/((2*n+1)*(1-z*z)))
for K,margin in [(R(5,3),R(489,10**6)),(R(21,10),R(45,1000))]:
    a=R(1,2)+h
    b=min(K/2,1)
    cost=a+2*(b-a)/(1+h-K/2)+2*log_upper((1+h-b)/h)
    print('K, upper cost, lower gap',K,float(cost),float(K-cost))
    assert K-cost>margin>R(48,100000)
assert R(2,3)-2*h==R(13,1500)
rng=Random(230685)
def prime(n):return n>=2 and all(n%i for i in range(2,isqrt(n)+1))
def sign(a,q):return (a+q//2)%q-q//2
def e(a,q):return exp(2j*pi*(a%q)/q)
def geom(k,q,n):return (1-e(k*n,q))/(1-e(k,q))
small=large=checks=comparisons=0
for _ in range(350):
    P=rng.choice((47,79,101,137))
    D=rng.randint((P+1)//2,3*P)
    T=rng.randint(4,P)
    Q=rng.randint(isqrt(P)+1,P//2)
    E=rng.sample(range(T+1),rng.randint(2,T))
    d=rng.randint(1,isqrt(P))
    n=2*P
    offset=R(rng.randint(0,100),101)
    bins=Counter()
    for q in range(Q+1,2*Q+1):
        if not prime(q) or D%q==0:continue
        observed=sum((n+i*D-d*l)%q==0 for i in E for l in range(1,P//d+1))/len(E)
        total=(P//d)/q
        for r in range(1,q):
            k=sign(d*r,q)
            B=1<<(abs(k).bit_length()-1)
            cell=int(T*((R(D*r,q)-offset)%1))
            bins[B,cell]+=1
            total+=e(n*r-k,q)*geom(-k,q,P//d)*sum(e(i*D*r,q) for i in E)/(q*len(E))
        assert abs(total-observed)<1e-8
        comparisons+=1
    for (B,cell),num in bins.items():
        # Count translates before multiplying by the original spacing bound.
        assert num<=(d+1)*(2+R(4*D*B,d*Q))*(1+R(4*Q*Q,D*T))
        u=R(d*Q,D*B)
        assert min(R(1),R(P,D)/u)**2*(1+u)<=6
        small+=int(u>1)
        large+=int(u<=1)
        checks+=1
print('occupied bins, correction cases, regular cases, Fourier comparisons',checks,small,large,comparisons)
assert small and large

# Attempt to find sparse exceptional sets in entire critical blocks.
def critical(P):
    x=round(P**(5/3))
    while x**3<P**5:x+=1
    while (x-1)**3>=P**5:x-=1
    end=2*x-2
    primes=bytearray([1])*(end+1)
    hit=bytearray(end+1)
    for q in range(2,end+1):
        if not primes[q]:continue
        primes[2*q::q]=bytes(end//q-1)
        if q>P:hit[q::q]=bytes([1])*(end//q)
    I=[p for p in range(3,P+1,2) if primes[p]]
    lo=x+x%2
    V=[sum(hit[n-p] for p in I) for n in range(lo,end+1,2)]
    p=I[-2]
    rows=[sorted(V[j::p]) for j in range(p)]
    # Take the worst quarter of each residue, deliberately data-dependent.
    worst=min(sum(r[:ceil(len(r)/4)])/ceil(len(r)/4) for r in rows if r)
    print('P, heights, poor, min normalized worst quarter',P,len(V),sum(v*log(P)/P<=.0002 for v in V),worst*log(P)/P)
    return len(V)
print('total heights',sum(critical(p) for p in (29,47,101,211,307,503,1009,2003)))
