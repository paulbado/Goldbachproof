"""Rational budget checks and finite mixed-modulus window checks."""
from fractions import Fraction as F
from math import pi, log
from cmath import exp
from random import Random
assert __debug__
K=F(5,3)
def upper(x):
    assert 1<=x<2
    return sum((-1)**(j-1)*(x-1)**j/j for j in range(1,42))
for hh,aa,tt in [(150,500,911),(160,501,912),(200,516,918),(250,533,926),(300,550,934),(333,561,940)]:
    h,a,t=(F(i,1000) for i in (hh,aa,tt))
    if hh==333:h=F(1,3)
    gap=K-F(1,2)-2*upper(1/(2*(1-a)))-t+a-6*upper(1+F(3,2)*(1-t))
    A=2*t-1-2*h
    B=K-2*a-h
    C=K-1-2*h
    D=-h
    assert gap>F(35,10000)
    assert max(A,B)>max(C,D)
    print(h,float(gap),'packing exponent',max(A,B),'poor-run exponent',max(A,B)+h)
h,a,t=F(32,100),F(501,1000),F(992,1000)
gap=K-F(1,2)-2*upper(1/(2*(1-a)))-t+a-8*(1/(1+t-K)-1/(2-K))
assert gap>F(81,1000) and gap-F(168,100)*F(4,100)>F(13,1000)
assert K-2*a-h==F(517,1500)>max(-h, K-1-2*h,2*t-1-2*h)
print('separate switched budget',float(gap))
rng=Random(230523)
def e(x):return exp(2j*pi*(x%1))
primes=[i for i in range(2,200) if all(i%d for d in range(2,i))]
tests=hits=0
for P in [17,29,47,67,97]:
    I=[p for p in primes if 2<p<=P]
    Q=[q for q in primes if P**.55<q<=P**.934]
    for _ in range(32):
        D=2*rng.randint(P//3,P)
        H=rng.randint(1,7)
        n=2*rng.randint(P,3*P)
        for q in Q:
            mu=log(q)*len(I)/q
            actual=sum(log(q) for i in range(H) for l in I if (n+i*D-l)%q==0)/H-mu
            approx=sum(log(q)/q*sum(e(-a*l/q) for l in I)*e(a*n/q)*
                       sum(e(a*i*D/q) for i in range(H))/H for a in range(1,q))
            assert abs(actual-approx)<1e-8
            tests+=1; hits+=int(D%q==0)
print('centered block identities and q dividing D',tests,hits)

# Optional numerical test of the entire critical block for selected P.
import sys
if "--critical" in sys.argv:
    from math import log,ceil
    import numpy as np
    total=0
    for P in [101,211,503,1009,2003,4001,8009]:
     X=round(P**(5/3))
     while X**3<P**5:X+=1
     while (X-1)**3>=P**5:X-=1
     end=2*X-2
     sieve=np.ones(end+1,dtype=bool)
     sieve[:2]=False
     for t in range(2,int(end**.5)+1):
        if sieve[t]:sieve[t*t::t]=False
     assert sieve[P]
     I=np.flatnonzero(sieve[:P+1])[1:]
     V=np.zeros(end+1,dtype=np.int8)
     for q in np.flatnonzero(sieve[P+1:])+P+1:
        V[q::q]=1
     d=2*I[-2]
     minimum=1; low=1; empty=0; trials=0
     H=ceil(P**.2)
     assert (H-1)**5<P<=H**5
     # every even height
     A=np.zeros((end-X)//2+1,dtype=int)
     for l in I:
        A+=V[X+(X%2)-l:end+1-l:2]
     for b in range(d//2):
        B=A[b::d]
        if len(B)<2*H:continue
        z=np.convolve(B,np.ones(2*H,dtype=int),'valid')
        trials+=len(z)
        minimum=min(minimum,z.min()*log(P)/(2*H*P))
        low=min(low,B.min()*log(P)/P)
        empty+=int(np.sum(B==0))
     total+=trials
     assert minimum>.657 and empty==0
     print(P,d,H,trials,minimum,low,empty,flush=True)
    print('window count',total)

# A negative packing exponent gives an all-window theorem.
d,h,a,t=map(lambda x:F(x,100000),(16680,49980,66690,99978))
assert 1+d>F(7,6) and 1+d+h<K
gap=K-F(1,2)-2*upper(1/(2*(1-a)))-t+a-8*(1/(1+t-K)-1/(2-K))
assert gap>F(56,10000) and gap-F(168,100)*F(2,1000)>F(2,1000)
powers=(K+d-2*a-h,d-h,K-1-2*h,2*t-1-2*h)
assert max(powers)==-F(1,25000)
print('all windows',float(gap),powers)
for h,d,a,t in [(200,20,521,922),(250,45,546,935),(300,70,571,947),(333,85,586,956),(400,120,621,972)]:
    h=F(1,3) if h==333 else F(h,1000)
    d,a,t=F(d,1000),F(a,1000),F(t,1000)
    g=K-F(1,2)-2*upper(1/(2*(1-a)))-t+a-6*upper(1+F(3,2)*(1-t))
    assert g>F(14,1000)
    e=max(K+d-2*a,d,K-1-h,2*t-1-h)
    assert K-1-d-e>=F(1,600)
    print('refinement',h,d,float(g),K-1-d-e)

# Direct progression theorem with variable K and switched tail.
d,h,a,t=map(lambda x:F(x,100000),(16680,49980,66690,99978))
assert d+1-F(7,6)==F(1,7500)
assert 1+d-a+F(1,2)==F(9999,10000)
assert t-h+F(1,2)==F(99998,100000)
for k,target in ((K,F(56,10000)), (F(19,10),F(78,1000))):
    gap=k-F(1,2)-2*upper(1/(2*(1-a)))-t+a-8*(1/(1+t-k)-1/(2-k))
    assert gap>target>F(19,10)*F(28,10000)
    print('direct margin',k,float(gap))

def check_direct():
    from math import ceil
    cases=0
    worst=1
    for P in (29,47,101,157,211,401,601):
        lo=ceil(P**(5/3))
        hi=int(P**1.9)
        H=ceil(P**.4998)
        assert (lo-1)**3<P**5<=lo**3
        assert hi**10<=P**19<(hi+1)**10
        assert (H-1)**5000<P**2499<=H**5000
        isprime=bytearray([1])*(hi+1)
        isprime[:2]=bytes(2)
        hit=bytearray(hi+1)
        for q in range(2,hi+1):
            if isprime[q]:
                isprime[q+q::q]=bytes(hi//q-1)
                if q>P: hit[q::q]=bytes([1])*(hi//q)
        I=[p for p in range(3,P+1,2) if isprime[p]]
        for _ in range(120):
            D=2*rng.randint(ceil(P/2),int(P**1.1668/2))
            assert D**2500<=P**2917
            end=hi-D*(H-1)
            if lo>=end:continue
            start=2*rng.randint((lo+1)//2,end//2)
            cnt=sum(hit[start+i*D-p] for i in range(H) for p in I)
            worst=min(worst,cnt*log(P)/(H*P))
            cases+=1
    print('finite direct tests, least normalized mean',cases,worst)
    assert worst>.0028
check_direct()
