"""Rational upper-sum certificate for Omega(qr)<=7 in the fixed-m label sieve."""
from fractions import Fraction as Q
from math import factorial
SCALE=10**12
def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
def log_bounds(x,n=32):
    assert 1<=x<=Q(7,2)
    v=(x-1)/(x+1)
    base=2*sum((v**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0))
    return base,base+2*v**(2*n+1)/((2*n+1)*(1-v*v))
def exp_lo(x,n=20):
    return sum((x**j/Q(factorial(j)) for j in range(n+1)),Q(0))
def exp_hi(x,n=20):
    return exp_lo(x,n)+x**(n+1)/Q(factorial(n+1))/(1-x/Q(n+2))
harm=sum((Q(1,k) for k in range(1,101)),Q(0))
glo=harm-(6*log_bounds(Q(2))[1]+log_bounds(Q(25,16))[1])-Q(1,200)
ghi=harm-(6*log_bounds(Q(2))[0]+log_bounds(Q(25,16))[0])-Q(1,200)+Q(1,120000)
assert glo>Q(577,1000) and ghi<Q(5773,10000)
Alo=Q(2535,100);Ahi=Q(254,10)
assert 8*exp_lo(Q(1154,1000))>Alo and 8*exp_hi(Q(11546,10000))<Ahi
def I_bounds(t):
    l,h=log_bounds(t/2)
    c=4/t-2/(t*t)-Q(3,2)
    return l+c,h+c
# independently recertify DHR lower bound
gain_int=0
for k in range(4267,6400):
    a=Q(k,1000);b=Q(k+1,1000);u=b-1
    Il=I_bounds(min(u,Q(4)))[0]
    Flo=max(Q(1),Alo/(u*u*(1-2*Il)))
    gain_int+=floor(SCALE*(b*b-a*a)*(Flo-1))
K=Q(4267,1000)**2-Q(gain_int,SCALE)
assert K<Q(51,10)
population=1-Q(51,10)/(17*Q(499,1000))**2
# sigma(u) lower bound with second DDE integration. Lower integrate J
# on grid 1/1000, using left numerator & I and right denominator.
gains={4000:0};gi=0
for k in range(4000,7000):
    a=Q(k,1000);b=Q(k+1,1000)
    I=max(Q(0),I_bounds(min(a-2,Q(4)))[0])
    gi+=floor(SCALE*Q(1,1000)*(a-2)**2*I/b**3)
    gains[k+1]=gi
siglo={}
for k in range(1000,7001):
    s=Q(k,1000)
    I=I_bounds(s)[1] if s>2 else Q(0)
    J=Q(gains.get(k,0),SCALE)
    siglo[k]=s*s/Ahi*(1-2*I+4*J)
    assert siglo[k]>0
# monotonicity lets use earlier grid points, and taking a running
# maximum of lower estimates (or capping at u=7) is also valid.
for k in range(1001,7001):siglo[k]=max(siglo[k],siglo[k-1])
xi=Q(41,100)
upper_int=0
for k in range(588,4100):
    a=Q(k,10000);b=Q(k+1,10000)
    s=17*(Q(499,1000)-b)
    # s>=1.513; the limiting relative level permits this grid or a limiting argument.
    fup=1/siglo[min(7000,floor(s*1000))]
    term=2*log_bounds(b/a)[1]*(1-a/xi)*fup
    upper_int+=ceil(SCALE*term)
upper=Q(upper_int,SCALE)
threshold=8-2/xi
margin=threshold*population-upper
print('bounds: gamma',float(glo),float(ghi),'K',float(K))
print('population lower',float(population),'weighted upper',float(upper),'threshold',float(threshold),'margin',float(margin),'count coefficient',float(margin/threshold))
assert margin>Q(5,1000),margin

# Finite diagnostic: variable X=N and the exact integral roughness test.
# The log-weight comparison is a numerical check, not the rational proof.
from math import log,isqrt
from collections import Counter
from bisect import bisect_right
LIM=500000
spf=list(range(LIM+1))
for p in range(2,isqrt(LIM)+1):
    if spf[p]==p:
        for v in range(p*p,LIM+1,p):
            if spf[v]==v:spf[v]=p
pr=[p for p in range(2,LIM+1) if spf[p]==p]
def factors(v):
    f=[]
    while v>1:
        p=spf[v];f.append(p);v//=p
    return f
hist=Counter();pairs=good=bad=rows=empty=0;total_weight=0.
for N in range(20000,LIM+1,140):
    for m in (3,7):
        if N%m==0:continue
        H=int(N/log(N)**3);Y=float(xi)*log(N)
        local=0
        for ell in pr[bisect_right(pr,H/2):bisect_right(pr,H)]:
            if ell%m!=N%m:continue
            q=(N-ell)//m;r=N-q
            fq,fr=factors(q),factors(r);fs=fq+fr
            if any(p**17<2*N for p in fs):continue
            if len(set([ell]+fs))!=1+len(fs):continue
            k=len(fs); w=sum(max(0.,1-log(p)/Y) for p in fs)
            assert w>=k-log(q*r)/Y-1e-10
            if k>=8:
                assert w>=float(threshold)-1e-10
                bad+=1
            else:good+=1
            if k==2:pairs+=1
            hist[k]+=1;rows+=1;local+=1;total_weight+=w
        if local==0:empty+=1
print('finite rows',rows,'good',good,'bad',bad,'pairs',pairs,'empty inputs',empty,'degree histogram',sorted(hist.items()),'mean weight',total_weight/rows)
