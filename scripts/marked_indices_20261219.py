"""Enclose the marked-index sieve and the discarded tail. Python 3.
The inequalities use exact integer and rational arithmetic.
"""
if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")

from math import factorial
from fractions import Fraction as F
S = 10**13
H = 3000                           # mesh in R_j
A = 600                            # height mesh
B = 2000                           # t mesh
T = 12000                          # u mesh and level denominator
assert A%3==B%2==0
assert T%(3*B)==0 and T%1000==0

def up(a,b):
    return -(-a//b)

# G(x)=2*rho(x-1). At v=j/H we use
# v*rho(v)=integral_{v-1}^v rho(y)dy and left rectangles.
rho=[S]*(H+1)
run=H*S
for j in range(H+1,7*H+1):
    rho.append(up(run,j))
    run+=rho[j]-rho[j-H]
def G(j):
    return 2*rho[j-H]
assert G(6*H)<8*S//10000 and G(7*H)<5*S//100000
# exp(4.2)>6*.455/.045, exp(6.5)>594
def explow(a,b):
    return sum(F(a,b)**j/factorial(j) for j in range(20))
assert 45*explow(42,10)>6*455 and explow(65,10)>594

# Upper R_j at x=i/H. The integrand is bounded by
# R_{j-1}((l+1)/H)/(l/H) on the l-th interval.
M=92*H
r=[0]*H+[S]*(M-H+1)
R=r[:10*H+1]
tail=[0]*(M+1)
for j in range(2,93):
    nxt=[0]*(M+1)
    run=0
    for i in range(j*H+1,M+1):
        l=i-H-1
        run+=up(r[l+1],l)
        nxt[i]=run
        if i<=10*H:
            R[i]+=run
        if j>=11:
            tail[i]+=run
    r=nxt
del nxt,r
assert all(a<=b for a,b in zip(tail,tail[1:]))

# For d=i/T, bound the two costs before discarding the tail.
# The optional shorter test integrates G(v/.011)/(v(d-v))
# for .045<=v<=.066 with decreasing G. Use left v, right v in d-v.
cost={}
lo,hi=45*T//1000,66*T//1000
for i in range(T//6,T//2+1):
    wide=R[up(100*H*T,99*i)]+up((2*G(7*H)+13*G(6*H))*T,2*i)
    short=R[up(H*T,i-lo)]+up((5*G(7*H)+21*G(6*H))*T,5*i)
    for l in range(lo,hi):
        short+=up(G(1000*H*l//(11*T))*T,l*(i-l-1))
    cost[i]=(wide,short)

def truncation(k):
    # For K<=k/A and u in [j/T,(j+1)/T], z>=c.
    # Use the left endpoint of u in 1/u and in (1-u)/c.
    start=(3*A-k)*T//(42*A)
    ans=0
    for j in range(start,455*T//1000):
        # c=max(.011, ((3-k/A)/6-(j+1)/T)/6)
        num=max(11*36*A*T,1000*((3*A-k)*T-6*A*(j+1)))
        arg=up(H*(T-j)*36000*A,num)
        assert 0<arg<=M
        ans+=up(tail[arg]*T,j*(T-j-1))
    return up(k*ans,A),up((2*k-A)*ans,2*A)

mv=[]
ms=[]
mt=[]
for k in range(5*A//3+1,2*A+1):
    x=y=0
    for j in range(B//2+1,B+1):
        i=max((B-j)*T//B, ((5*A-k)*B-2*A*j)*T//(6*A*B))
        a,b=cost[i]
        x+=a
        y+=b
    base=(2*k-2-A)*S//(2*A)
    mv.append((base-up(x,B),k))
    raw,reduced=truncation(k)
    ms.append((base-up(y,B)-raw,k))
    mt.append((base-up(y,B)-reduced,k))
for label,rows in [('wide',mv),('3 to 11',ms),('3 to 11 with small prime subtraction',mt)]:
    lower,end=min(rows)
    print(label,lower/S,'cell ending at',end/A)

assert 1000*min(mt)[0]>36*S
assert 1000*min(mv)[0]>241*S and 1000*min(ms)[0]>21*S

# Finite tests of the least-factor identity, including repeated primes.
def factors(n):
    j=2
    out=[]
    while j*j<=n:
        while n%j==0:
            out.append(j)
            n//=j
        j+=1
    if n>1:
        out.append(n)
    return out

for i in range(1,5001):
    f=factors(i)
    least=min(f,default=10**9)
    for Z,Y in [(2,13),(5,23),(10,25)]:
        initial=int(least>Z)
        for p in set(f):
            if Z<p<=Y:
                g=f.copy()
                g.remove(p)
                r=min(g,default=10**9)
                cut=min(p-1,1+Y-p)
                initial-=int(r>cut)
                initial+=int(cut<r<p)
        assert initial==int(least>Y)
print("Thresholds and mark identity passed")
