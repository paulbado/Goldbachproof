"""Exact arithmetic for the rough-composite subtraction budget, not a prime theorem."""
from fractions import Fraction as F
SCALE=10**12

def log_unit(x):
    # 1<=x<=2, positive atanh series, exact geometric tail
    assert 1<=x<=2
    t=(x-1)/(x+1); p=t; a=F(0)
    for k in range(10):
        a+=2*p/(2*k+1); p*=t*t
    return a,a+2*p/(21*(1-t*t))
LOG2=log_unit(F(2))
def log_bounds(x):
    assert x>=1
    k=0
    while x>=2:
        x/=2; k+=1
    a,b=log_unit(x)
    return a+k*LOG2[0],b+k*LOG2[1]
def down(x):
    return (x*SCALE).numerator//(x*SCALE).denominator

def A_lower(y):
    return 1+y*y/4-y**3/6+y**4/32

def barrier(lam, target):
    # g is HALF the per-unit-log-scale coefficient.
    assert 1/lam-log_bounds(3/lam-1)[1]/2 > target
    assert F(11,20)*4/(2*lam)-log_bounds(4/lam-1)[1]/2 > target
    assert F(11,20)/(2*lam)>1/(2*(4-lam))
    N=4000
    b=min(A_lower(F(i,N))/lam-log_bounds((3+F(i+1,N))/lam-1)[1]/2
          for i in range(N))
    assert b>target
    return float(b)

# Independently certify e^{-gamma}>.55:
# gamma< H_64-log 64 < .59; positive power series bounding e^.59.
from math import factorial
assert sum(F(1,j) for j in range(1,65))-6*LOG2[0]<F(59,100)
x=F(59,100); expupper=sum(x**k/factorial(k) for k in range(13)) + (x**13/factorial(13))/(1-x/14)
assert expupper < F(20,11)
for lam,target in [(F(1,2),F(11735,10000)),(F(21,40),F(1106,1000)),(F(251,500),F(11679,10000))]:
    print("lambda, certified barrier floor:",float(lam),barrier(lam,target))
assert F(93,100)*F(11735,10000)+F(7,100)*F(1106,1000)>F(7,6)

K=F(1667,1000); eta=F(1,2000); cross=4*K/9
def L(t):return max((14-K-10*t)/14,1-K/6-t/2)-eta
assert F(1,2)<cross<1 and cross>K/3
# A = integral_0^.5 log(1+x)/(2+x) <= integral of positive Taylor upper products.
coeff1={1:F(1),2:-F(1,2),3:F(1,3)}
coeff2={0:F(1,2),1:-F(1,4),2:F(1,8)}
A=sum(a*b*F(1,2)**(i+j+1)/(i+j+1) for i,a in coeff1.items() for j,b in coeff2.items())
C0=F(14,5)*log_bounds(L(F(1,2))/L(cross))[1]+4*log_bounds(L(cross)/L(F(1)))[1]
U=(1+A)*C0
assert U < F(31,10)
print("Sifted coefficient upper:",float(U))

# C2+3 expected normalized mass: monotone outer left rectangles,
# inner lower rectangles for positive decreasing log, maximum denominator.
def b3_lower(u, n=200):
    assert 0<u<F(1,3)
    H=(1-3*u)/n; z=0
    for j in range(n):
        a=u+j*H; b=a+H
        m=F(1,4) if a<=F(1,2)<=b else max(a*(1-a),b*(1-b))
        r=(1-b-u)/u
        z+=down(H*log_bounds(r)[0]/(3*m))
    return F(z,SCALE)
N=200; H=F(1,2*N); c=0
for j in range(N):
    u=2*L(F(1,2)+j*H)/7
    c+=down(H*(log_bounds((1-u)/u)[0]+b3_lower(u)))
C=F(c,SCALE)
assert C > F(196,100)
assert U-F(194,100) < F(7,6)
print("Mean composite correction lower:",float(C))
print("Sufficient correction 1.94; resulting upper coefficient <",float(U-F(194,100)))
tau=F(1,100000); c0=2-K
# Omitted lower and upper power strips: BT and existing Theorem S.
tail=2*tau/(F(1,2)-tau)+8*tau/(c0*(c0-tau))
assert U+tail < F(3099,1000)
assert C-16*tau > F(196,100)
assert U+tail-F(194,100) < F(1159,1000)
print("Sifted plus endpoint budget upper:",float(U+tail))
print("Mean correction on compact strip lower:",float(C-16*tau))
# Exact finite sieve/composite partition, irrespective of asymptotic constants.
from math import isqrt
checks=0
for P in (1009,5003,10007):
    spf=list(range(P+1))
    for p in range(2,isqrt(P)+1):
        if spf[p]==p:
            for a in range(p*p,P+1,p):
                if spf[a]==a:spf[a]=p
    om=[0]*(P+1)
    for a in range(2,P+1):om[a]=1+om[a//spf[a]]
    qlist=[q for q in range(isqrt(P)+1,P+1) if spf[q]==q]
    N=2
    lo=0; hi=P*P
    while hi-lo>1:
        mid=(lo+hi)//2
        if mid**3>=P**5:hi=mid
        else:lo=mid
    N=hi+hi%2
    for off in range(0,60,2):
        n=N+off
        if n**1000>P**1667:continue
        for q in qlist:
            labels=[a for a in range(n%q,P+1,q) if a>=3 and a%2]
            for z in (3,5,7):
                rough=[a for a in labels if spf[a]>z]
                p=sum(om[a]==1 for a in rough)
                c2=sum(om[a]==2 for a in rough)
                c3=sum(om[a]==3 for a in rough)
                c4=sum(om[a]>=4 for a in rough)
                assert len(rough)==p+c2+c3+c4
                assert sum(spf[a]==a for a in labels)==p+sum(spf[a]==a and a<=z for a in labels)
                checks+=1
print("Exact finite block/height/cutoff partition comparisons:",checks)
