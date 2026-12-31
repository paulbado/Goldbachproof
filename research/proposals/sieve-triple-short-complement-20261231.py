"""Exact rational verification of the BT+BV triple/short-cofactor complement cuts."""
from fractions import Fraction as Q
from math import factorial
K0=Q(5,3)
def logbd(x,n=20):
    if x<1:
        lo,hi=logbd(1/x,n)
        return -hi,-lo
    z=(x-1)/(x+1)
    lo=2*sum((z**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0))
    return lo,lo+2*z**(2*n+1)/(Q(2*n+1)*(1-z*z))
def expneg(x,n=12):
    assert 0<=x<=1 and n%2==0
    hi=sum(((-x)**j/factorial(j) for j in range(n+1)),Q(0))
    lo=hi+(-x)**(n+1)/factorial(n+1)
    return lo,hi
def Uhi(b):
    return 2*(b*logbd(2*b)[1]+(1-b)*logbd(2*(1-b))[1])
def Glo(c):return c/2-1+expneg(c/2)[0]
def Fmin(b,K,c):return (3*b-K)*c+Glo(c)
b=Q('.59')
U=Uhi(b)
assert U<Q('.032577268')
assert Fmin(b,K0,Q('.24534'))>U
assert Fmin(b,K0+Q('.0001'),Q('.246'))>U
assert (U-Fmin(b,K0+Q('.0001'),Q('.2')))/Q('.08')<Q('.088665')
print('endpoint triple c<.24534; uniform narrow c<.246; c>=.2 gives low-double c<.088665')
# H(c)=rU+C c-(1+r)G(c); G convex. Upper bound on H for all 0<=c<=1,
# using one rigorous tangent and the trivial support c<=1.
def Hbound(K,b,s0,c0):
    r=(s0-1)/(2*b-s0)
    C=K-1-r*(3*b-K)
    assert 1<s0<2*b and 3*b>K and 0<=c0<=1
    elo,ehi=expneg(c0/2)
    glo=c0/2-1+elo
    dlo=(1-ehi)/2; dhi=(1-elo)/2
    upper=r*Uhi(b)+(1+r)*(c0*dhi-glo)+max(Q(0),C-(1+r)*dlo)
    return upper
end=Hbound(K0,Q('.618'),Q('1.17'),Q('.2143'))
print('endpoint s0=1.17 upper',float(end),'gap',float(K0-Q('1.5')-end))
# Can tighten tangent by precise center
# uniform 5/3 <= K <= 1.67 with s0=K-.5+.001
# For a whole K cell use its upper edge in BOTH s0 and K; the pointwise
# excess inequality for actual K <= K_hi then uses this fixed larger s0.
gaps=[]
n=34
for j in range(n):
    l=K0+(Q('1.67')-K0)*j/n
    h=K0+(Q('1.67')-K0)*(j+1)/n
    b=Q('.61525')+Q('.91')*(h-K0)
    s0=h-Q('.5')+Q('.001')
    c0=Q('.21724')+Q('.82')*(h-K0)
    v=Hbound(h,b,s0,c0)
    gaps.append(l-Q('1.5')-v)
assert min(gaps)>Q('.0021')
print('uniform moving threshold minimum rational gap',float(min(gaps)))
# Endpoint use a high precision rational center.
b=Q('.6178');s0=Q('1.17');c0=Q('.21472')
end=Hbound(K0,b,s0,c0)
assert K0-Q('1.5')-end>Q('.0021')
print('endpoint sharper',float(end),'gap',float(K0-Q('1.5')-end))
# exact low-shape coefficients in P from weighted certificate, only tiny pattern support
import ast
src=open('weighted-I-janossy-uniform-20261231.py').read()
dual=ast.literal_eval(src.split('dual = ',1)[1].split('\nK=Q',1)[0])
from math import prod
def f(n,m):return prod(prod(range(a-k+1,a+1)) if k<=a else 0 for a,k in zip(n,m))
def A(n):return Q(sum(v*f(n,m)*(1 if k!='partialBV' else -1) for (k,m),v in dual),10**16)+Q('0.0000000000001704')
patterns=[((0,0,1)+(0,)*7,Q('.8617')),((1,1)+(0,)*8,Q('.9939')),((3,)+(0,)*9,Q('1.3624'))]
for n,c in patterns:assert A(n)>=c
print('exact inherited dual complementary triple pattern credits verified')
# Small finite rows: pointwise classification/BT test inequalities, no assertion
# of asymptotic cap from finite experiments.
def primes(n):
    sieve=bytearray(b'\1')*(n+1);sieve[:2]=b'\0\0'
    for p in range(2,int(n**.5)+1):
        if sieve[p]:sieve[p*p:n+1:p]=b'\0'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if sieve[p]]
from math import log,ceil
checked=0
for P in (101,503,1009,2003):
    ps=primes(P)
    hh=[q for q in ps if q*q>P]
    for N in range(2*ceil(P**(5/3)/2),2*ceil(P**(5/3)/2)+200,2):
        K=log(N,P);b=.618;s0=1.17;r=(s0-1)/(2*b-s0)
        for ell in ps[1:]:
            qs=[q for q in hh if (N-ell)%q==0]
            ts=[log(q,P) for q in qs];s=sum(ts)
            debit=sum(max(0,b-t) for t in ts)
            if len(qs)==3:
                w=log((N-ell)//prod(qs),P)
                assert debit+1e-12>=3*b-K+w
            if len(qs)==2 and s<=s0:
                assert s-1<=r*debit+1e-12
            if len(qs)==2 and s>K-.5:
                assert (N-ell)//prod(qs)<P**.5
            checked+=1
print('finite pointwise support checks',checked)
