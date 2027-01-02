from fractions import Fraction as F
from itertools import combinations
from math import log, gcd, isqrt
from random import Random

# Exact upper enclosure of regional charge, rounded cellwise upward.
h=F('.9217'); K0=F(5,3); K1=F('1.68')
s0=F('1.181'); s1=F('1.247'); s2=F('1.31')
def logub(v,n=8):
    x=(v-1)/(v+1)
    assert 0<=x<1
    return 2*sum((x**(2*j+1)/F(2*j+1) for j in range(n)),F(0))+2*x**(2*n+1)/(F(2*n+1)*(1-x*x))
def up(x):
    den=10**14
    return F(-(-x.numerator*den//x.denominator),den)
def upper_integral(a,b,f,n=10000):
    step=(b-a)/n
    return sum((up(step*f(a+i*step,a+(i+1)*step)) for i in range(n)),F(0))
J0=upper_integral(F(1),s0,lambda l,r:(F(1,2)-h/(3*r))*logub(2*r-1))
J1=upper_integral(s0,s1,lambda l,r:(1-h/r)*logub(2*r-1))
J2=upper_integral(s1,s2,lambda l,r:(1-h/r)*logub((F('1.994')-l)/(2*l-F('1.994'))))
J=J0+J1+J2
U=upper_integral(h,F(1),lambda l,r:12*(r-h)/(r*(5-K0-2*r)))
d=F('.2828'); x=d/2
V=(K0-h-F('.5'))*d+x-x*x/2+x**3/6
margin=K0-F('.5')-h-U-J-V
print('J components',float(J0),float(J1),float(J2),'J',float(J),'U',float(U),'margin',float(margin))
assert J<F('.016476')
assert margin>F('.00005')
assert 1-d-12*(1-h)**2/(2*h*(3-K1)**2)>0

# Finite, non-proof sanity test of actual row inequality and exact integer floors.
rng=Random(20270102)
h=float(h); s0=float(s0); s1=float(s1); s2=float(s2)
def primes_to(P):
    a=bytearray(b'\1')*(P+1);a[:2]=b'\0\0'
    for i in range(2,isqrt(P)+1):
        if a[i]: a[i*i:P+1:i]=b'\0'*((P-i*i)//i+1)
    return [i for i,b in enumerate(a) if b]
def inside(u,t):
    return u+t<=s2 and t+u/2<=.997
rows=counts=triples=outside=0
worst=float('inf')
for P in (101,509,1009,5003,10007):
    ps=primes_to(P); high=[q for q in ps if q*q>P]
    w={q:log(q)/log(P) for q in high}
    lo=int(P**(5/3))+2; hi=int(P**1.68)
    if lo>=hi: continue
    for _ in range(24):
        N=2*rng.randrange((lo+1)//2,(hi//2)+1)
        row={p:[] for p in ps if p!=2}
        for q in high:
            for p in range(N%q,P+1,q):
                if p in row:row[p].append(w[q])
        for xs in row.values():
            rows+=1
            assert len(xs)<=3
            triples+=len(xs)==3
            assert sum(xs)<=log(N)/log(P)+1e-12
            deficit=sum(x-min(x,h) for x in xs)
            C=0.
            for u,t in combinations(xs,2):
                if u+t<=s0: C+= (u+t)/2-h/3
                elif inside(u,t): C+=u+t-h
            W=0.
            if len(xs)==2 and not inside(*xs):
                assert sum(xs)>s1-1e-12
                outside+=1
                W=sum(min(x,h) for x in xs)-h
            gap=h+deficit+C+W-sum(xs)
            worst=min(gap,worst)
            assert gap>=-1e-12
        for _ in range(300):
            q,r=sorted(rng.sample(high,2))
            D=q*r
            d=rng.choice((1,2,3,4,5,7,11,16,29,31))
            if gcd(D,d)!=1:continue
            b=rng.randrange(d)
            k0=(N-b)*pow(D,-1,d)%d if d!=1 else 0
            F1=(N-1-k0*D)//(d*D)-(N-P-1-k0*D)//(d*D)
            F2=sum(1 for ell in range(1+(b-1)%d,P+1,d) if (N-ell)%D==0)
            counts+=1
            assert F1==F2
print('finite rows',rows,'triples',triples,'outside-poly doubles',outside,'min gap',worst,'floor identities',counts)
