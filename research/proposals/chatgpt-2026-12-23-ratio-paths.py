"""Exact envelope checks and finite ratio path tests, standard library only."""
from fractions import Fraction as F
from math import gcd,isqrt,log
from collections import defaultdict
from random import Random

assert __debug__
def log_hi(x):
    assert x>=1
    y=(x-1)/(x+1)
    return 2*sum(y**j/j for j in range(1,26,2))+2*y**27/(27*(1-y*y))
m=F(73,100)
a=F(8649,10000)
K=F(5,3)
cuts=[0,501]+list(range(510,600,10))+[730]
costs=[]
for i,(r0,R0) in enumerate(zip(cuts,cuts[1:])):
    r,R=F(r0,1000),F(R0,1000)
    c=m-r
    if i==0:
        v,z=a,F(1,2)
    else:
        d=2 if i==1 else 3
        f=m-c/(2*d)
        z=F(1,6)+f/2-F(1,2000)
        v=F(5,12)+3*f/4-F(1,2000)
        u=(5-K-2*v)/6-F(1,5000)
        assert a<v<1 and z+v<K and z<v and 2*u+v<K and u+a>1
        assert 6*u<5-K-2*v and d*c<K-1
        assert c+v+z-1-(K-1)<c/(2*d)
        assert v-u<f and K-1<f and v+z<1+f and K+2*z<2+f
        # small denominators at split J<=P^j
        j=c*(1-F(1,2*d))
        assert c+d*j-(K-1)<c/2 and c-j==c/(2*d)
    def lam(t):return 2+m-R-2*t-F(1,5000)
    w=max(v,min(F(1),F(3,5)*(lam(0)-F(5,9))))
    for t in (v,w):
        assert 0<lam(t)<F(1,2)
        assert 2*t+2*lam(t)-m<2 and 2*t+lam(t)+R-m<2
    C=a+2*(v-a)/z+log_hi(lam(v)/lam(w))+6*log_hi(1+F(3,2)*(1-w))
    print(i,'C upper',float(C), 'v,w',float(v),float(w))
    assert C<K*(1-F(9,1000))
    costs.append(C)
print("max, min surviving fraction",float(max(costs)),float(1-max(costs)/K))

rng=Random(2392)
def apply(A,p):
    return [sum(x*y for x,y in zip(row,p)) for row in A]
checks=paths=edges=0
for trial in range(120):
    P=rng.choice([37,101,211,503,2003,9001])
    X=round(P**(5/3))
    grid=list(range((X+1)//2,X,P))
    n=sorted(rng.sample(grid,rng.randint(1,min(len(grid),24))))
    C=len(n)
    B=2**rng.randint(1,4)
    H=B*rng.choice([2,4,8])
    S=H*P
    arrays=defaultdict(lambda:[[0]*C for i in range(C)])
    for k in range(B//2,2*B):
        for l in range(B//2,2*B):
            if max(k,l)<B:continue
            den=max(k,l)//gcd(k,l)
            J=1<<(den.bit_length()-1)
            A=arrays[J]
            for i,x in enumerate(n):
                for j,y in enumerate(n):
                    if abs(k*x-l*y)<=S:
                        A[i][j]+=1
                        edges+=1
    for J,A in arrays.items():
        assert all(A[i][j]==A[j][i] for i in range(C) for j in range(C))
        p=[1]*C
        for d in (1,2,3):
            p=apply(A,p)
            paths+=sum(p)
            # Stress tests with deliberately loose constants. No asymptotic inference.
            direct=(F(C*B,J)+F(C*J*S,X))*128
            if d==1:assert max(p)<=direct
            if d>1:
                estimate=H**d*(isqrt(C)+1+F(C*J**d*P,X))*128**d
                assert max(p)<=estimate
                checks+=1
print("edges, walks incl. length 1, power tests",edges,paths,checks)

# A path where cancelling across two reduced ratios matters.
assert F(5,7)*F(7,5)==1 and gcd(5*7,7*5)==35
# Exhaustive critical block minima after selecting the lowest counts.
worst=(100,)
total=0
for P in [29,47,71,101,151,211,307,503,1009,2003,4001]:
    low=round(P**(5/3))
    while low**3<P**5:low+=1
    top=2*low
    while top**3>8*P**5:top-=1
    ps=[p for p in range(2,P+1) if all(p%j for j in range(2,isqrt(p)+1))]
    smooth=bytearray(top+1)
    smooth[1]=1
    for q in ps:
        for i in range(q,top+1,q):smooth[i]|=smooth[i//q]
    V=sorted(sum(1-smooth[N-l] for l in ps[1:]) for N in range(low+low%2,top+1,2))
    total+=len(V)
    M=1
    while M**100<P**73:M+=1
    worst=min(worst,(sum(V[:M])*log(P)/(P*M),P,M))
    assert V[M-1]*log(P)/P>.009
print('heights and minimum',total,worst)
