"""Exact budget bounds and finite checks of the progression determinant sieve."""
from fractions import Fraction as F
from math import gcd, log, pi, isqrt
from cmath import exp
from random import Random
assert __debug__
def cost(h):
    x=1/(2*h)
    z=(x-1)/(x+1)
    assert 0<z<1
    n=20
    lo=F(1,2)+h+4*sum(z**(2*j+1)/(2*j+1) for j in range(n))
    return lo,lo+4*z**(2*n+1)/((2*n+1)*(1-z*z))
K=F(5,3)
assert cost(F(32888858,10**8))[0]>K>cost(F(32888860,10**8))[1]
gap=K-cost(F(329,1000))[1]
print('lower gap, limiting row bound',float(gap),float(gap/K))
assert gap>F(56,100000) and gap/K>F(3,10000)
rng=Random(61223)
def prime(n):return n>=2 and all(n%u for u in range(2,isqrt(n)+1))
def e(a,q):return exp(2j*pi*((a%q)/q))
def signed(a,q):return (a+q//2)%q-q//2
def geom(a,q,t):return (1-e(a*t,q))/(1-e(a,q))
tests=zero=nonzero=0
for _ in range(2500):
    P=rng.choice((101,157,233,337,503))
    q=rng.choice([q for q in range(P//3,P) if prime(q)])
    d=rng.randint(1,isqrt(P))
    D=2*rng.randint(P//5,2*P)
    if D%q==0:continue
    H=rng.randrange(3,36)
    n=2*rng.randrange(P,P*P)
    U=P//d
    direct=sum((d*v-n-i*D)%q==0 for i in range(H) for v in range(1,U+1))/H
    approx=U/q
    seen=set()
    for r in range(1,q):
        k,y=signed(d*r,q),signed(D*r,q)
        assert k*y and (k,y) not in seen
        seen.add((k,y))
        assert (D*k-d*y)%q==0
        term=e(k-r*n,q)*geom(k,q,U)*geom(-y,q,H)/(H*q)
        approx+=term
        assert abs(term)<=q/(H*abs(k*y))+1e-10
        if D*k==d*y:
            zero+=1
            g=gcd(D,d)
            u=k//(d//g)
            assert k==d//g*u and y==D//g*u
            assert g*g*abs(k*y)==d*D*u*u
        else:nonzero+=1
    assert abs(approx-direct)<1e-8
    tests+=1
print('Fourier checks, zero and nonzero determinant modes',tests,zero,nonzero)
assert zero and nonzero

def sweep(P):
    # Exhaust all even steps in [P,P^1.328] and all even starts in the critical block.
    x=round(P**(5/3))
    while x**3<P**5:x+=1
    while (x-1)**3>=P**5:x-=1
    end=2*x-2
    H=round(P**.329)
    while H**1000<P**329:H+=1
    while (H-1)**1000>=P**329:H-=1
    upper=round(P**1.328)
    while upper**125>P**166:upper-=1
    while (upper+1)**125<=P**166:upper+=1
    primes=bytearray([1])*(end+1)
    hit=bytearray(end+1)
    for q in range(2,end+1):
        if primes[q]:
            primes[2*q::q]=bytes(end//q-1)
            if q>P:hit[q::q]=bytes([1])*(end//q)
    labels=[l for l in range(3,P+1,2) if primes[l]]
    lo=x+x%2
    V=[sum(hit[n-l] for l in labels) for n in range(lo,end+1,2)]
    worst=(1e9,0,0)
    cases=0
    for step in range((P+1)//2,upper//2+1):
        count=len(V)-(H-1)*step
        for j in range(min(step,count)):
            total=sum(V[j:j+H*step:step])
            for i in range(j,count,step):
                if i>j:total+=V[i+(H-1)*step]-V[i-step]
                cases+=1
                worst=min(worst,(total,lo+2*i,step*2))
    assert cases and worst[0]*log(P)/(H*P)>.0003
    print('P,H,cases,min normalized average,start,D',P,H,cases,worst[0]*log(P)/(H*P),*worst[1:])
    return cases
print('all windows tested',sum(sweep(p) for p in (29,47,71,101,157,211,307)))
