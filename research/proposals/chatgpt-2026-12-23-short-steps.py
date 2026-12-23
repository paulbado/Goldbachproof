"""Exact budgets and finite tests for small-step determinant averaging."""
from fractions import Fraction as F
from math import isqrt,log,ceil,gcd
from random import Random
from collections import Counter
assert __debug__
def log_up(x):
    assert 1<x<3
    y=(x-1)/(x+1)
    return 2*(sum(y**i/i for i in range(1,42,2))+y**43/(43*(1-y*y)))
for lo,hi,h,a,goal in [(0,100,492,692,14),(0,200,521,660,11),
                       (0,234,531,648,9),(234,1530,531,648,9),
                       (500,1466,467,717,12),(600,1440,441,741,9),
                       (750,1400,401,776,18),(900,1358,359,809,26),
                       (1000,1328,329,829,3)]:
    lo,hi,h,a=[F(x,1000) for x in (lo,hi,h,a)]
    assert a>h and a>F(1,2)
    if lo==0:
        assert a<=h+F(1,5) and 2*a<=1+h-hi and h>=F(4,10)
    else:
        assert a<=h+min(lo,1)/2 and hi<1+h
    C=a+2*log_up((1+h-a)/h)
    assert 1-F(3,5)*C>F(goal,10000)
    print('step exponents, h, cutoff, certified V',*(float(z) for z in (lo,hi,h,a,1-F(3,5)*C)))
def primes(P):
    return [q for q in range(2,P+1) if all(q%j for j in range(2,isqrt(q)+1))]
R=Random(9100)
tests=Counter()
for _ in range(50000):
    q=R.choice([31,101,131,211,401])
    D=2*R.randint(1,320)
    if D%q==0: continue
    d=R.randint(1,700)
    if d%q==0:tests['q divides d']+=1;continue
    r=R.randint(1,q-1)
    y=(D*r+q//2)%q-q//2
    k=(d*r+q//2)%q-q//2
    assert (D*k-d*y)%q==0
    if D*k==d*y:
        g=gcd(d,D)
        assert k*g%d==0 and y*g==D*(k*g//d) and g*abs(k)>=d
        tests['zero']+=1
    else: tests['nonzero']+=1
    # Dirichlet separation on narrow arcs
    if 4*abs(y)<q:
        T=ceil(3*D*q/abs(y))
        f=F(r,q).limit_denominator(T)
        if abs(f-F(r,q))<=F(1,T*f.denominator):
            assert 2*f.denominator*abs(y)>=q
            tests['rational']+=1
print(tests)
count=0
worst=(5,)
for P in [29,47,71,101,151,211,307]:
    X=round(P**(5/3))
    while X**3<P**5:X+=1
    sm=bytearray(2*X+1)
    sm[1]=1
    ps=primes(P)
    for p in ps:
        for i in range(p,2*X+1,p):sm[i]|=sm[i//p]
    base=X+X%2
    V=[sum(1-sm[N-l] for l in ps[1:]) for N in range(base,2*X,2)]
    for exp in [.492,.531]:
        H=ceil(P**exp)
        for d in range(1,(len(V)-1)//(H-1)+1):
            if exp==.492 and 2*d>max(2,P**.1):break
            if 2*d>P**1.53:break
            for j in range(d):
                A=V[j::d]
                if len(A)<H:continue
                z=sum(A[:H])
                for i in range(len(A)-H+1):
                    if i:z+=A[i+H-1]-A[i-1]
                    worst=min(worst,(z*log(P)/(P*H),P,base+2*(j+i*d),2*d,H))
                    count+=1
print(count,worst)
