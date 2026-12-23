"""Rational integration certificates and finite tests of the energy calculation."""
from fractions import Fraction as F
from math import pi,sin,cos,sqrt,isqrt
from cmath import exp
from random import Random
assert __debug__
def log_up(x):
    assert 1<=x<3
    u=(x-1)/(x+1)
    return 2*(sum(u**j/j for j in range(1,41,2))+u**41/(41*(1-u*u)))
K=F(5,3)
for m,r,b in [(F(2,3),F(380,1000),15),(F(7,10),F(455,1000),53),
              (F(3,4),F(54,100),44),(F(4,5),F(62,100),115)]:
    a=(1+m)/2
    if r<=F(1,2):
        C=a+2*log_up(1/(2*r))+log_up(r/(m-r))
    else:
        C=a+log_up((1-r)/(m-r))
    print(float(m),float(r),float(C),float(1-C/K))
    assert K-C>K*b/10000+F(4,100000)
    if m==F(2,3):assert C<F(16641,10000)
def Fej(x,H):
    if abs(sin(pi*x))<1e-10:return H
    return (sin(pi*H*x)/sin(pi*x))**2/H
def phases(x):
    return exp(2j*pi*x)
rng=Random(901124)
n=0
for J in range(1,161):
    for j in range(300):
        x=rng.random() if j else 0
        G=abs(sum(phases(i*x) for i in range(1,J+1)))
        assert G<=16*sum(Fej(x,2**k) for k in range(J.bit_length()))+1e-8
        n+=1
print('majorants',n)
# Test the integral exactly by quadrature on more samples than its Fourier degree.
k=0
for _ in range(120):
    P=rng.randint(13,110)
    d=rng.randint(1,isqrt(P))
    H=rng.randint(1,P//d)
    ns=sorted(rng.sample(range(4*P),rng.randint(2,20)))
    ws=[rng.randint(1,15) for i in ns]
    W=sum(ws)
    T=5*P+1
    v=sum(abs(sum(w*phases(x*i/T) for w,x in zip(ws,ns))/W)**2*
          Fej(d*i/T,H) for i in range(T))/T
    y=sum(w*z*max(0,H-abs(x-b)//d) for w,x in zip(ws,ns)
          for z,b in zip(ws,ns) if (x-b)%d==0)/(H*W*W)
    assert abs(v-y)<1e-10
    k+=1
print('weighted identities',k)
def primes(n):
    return [p for p in range(2,n+1) if all(p%a for a in range(2,isqrt(p)+1))]
count=0
worst=(2,)
for P in (29,47,71,101,151,211,307,401,503):
    X=round(P**(5/3))
    while X**3<P**5:X+=1
    sm=bytearray(2*X+1)
    sm[1]=1
    ps=primes(P)
    for p in ps:
        for i in range(p,2*X+1,p):sm[i]|=sm[i//p]
    for N in range(X+X%2,2*X,2):
        V=sum(1-sm[N-l] for l in ps[1:])
        from math import log
        worst=min(worst,(V*log(P)/P,P,N,V))
        count+=1
print('heights',count,'minimum scaled witness count',worst)
