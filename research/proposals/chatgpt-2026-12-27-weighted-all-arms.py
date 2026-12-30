"""Rational uniform scalar certificate and finite genuine-row checks."""
from fractions import Fraction as F
from math import log, isqrt
from collections import Counter
from random import Random

K0=F(5,3); K1=F(12,7); BUDGET=F(7,24)
c=F(6299,10000)
assert 4*c**3<1
def logB(x,upper=True):
    z=(x-1)/(x+1)
    assert 0<=z<1
    v=2*sum(z**(2*j+1)/F(2*j+1) for j in range(16))
    if upper: v+=2*z**33/(33*(1-z*z))
    return v
def marginal(K,A0,B,h):
    A=A0-K
    return F(12)/A*(-h*logB(1/h,False)+(A/B-h)*logB((A-B*h)/(A-B)))
def pair(K,h,l,steps=1600):
    C=4/(2-K); du=(min(F(1),1/l)-F(1,2))/steps
    tot=F(0)
    for j in range(steps):
        u0=F(1,2)+du*j;u1=u0+du
        A=1-l*u0;B=min(u1,h)-h
        if A<=0:continue
        a=max(F(1,2),-B/A);b=min(u1,K-u0)
        if b<=a:continue
        # integrate the positive u-cell majorant over t, with correct log sign
        v=du/u0*(A*(b-a)+B*logB(b/a,False))
        n=v*10**12
        tot+=F(-(-n.numerator//n.denominator),10**12)
    return C*tot
def triple(K,h,l,steps=200):
    C=4/(2-K);db=(K-F(3,2))/steps
    assert 1-l*c>0
    return F(2,3)*C*db*sum(max(F(0),(1-l*c)*(i*db)+F(3,2)-h-l*c*F(3,4))*(i*db)**2/(1+2*i*db) for i in range(1,steps+1))
def cells(h,l,steps=120):
    # no AP2 exceptional region; the support is separated uniformly
    v=K1-1
    assert v<h and l*v<1 and 2*v-h-l*v*v<0
    for i in range(steps):
        k=K0+(K1-K0)*i/steps;kk=K0+(K1-K0)*(i+1)/steps
        yield k,kk,pair(kk,h,l),triple(kk,h,l)

h=F(1);l=F(96,100)
best=[F(100),F(100)]
for k,kk,p,t in cells(h,l):
    for j,w in enumerate([F(0),F(5,1000)]):
        g=(k-F(1,2)-h-p-t-w*(kk-h))/l
        assert g>0
        best[j]=min(best[j],4*g**3/BUDGET**2)
assert best[0]>F(229,1000)
assert best[1]>F(215,1000)
print("No profile: zero witnesses / <=.005 witnesses",*[float(x) for x in best])

h=F(914,1000);l=F(1076,1000)
base=list(cells(h,l))
for A0,B,w,R0,rr,c0 in [
    (6,3,F(0),F(410,1000),F(367,1000),F(78,10000)),
    (5,2,F(0),F(406,1000),F(366,1000),F(77,10000)),
    (6,3,F(5,1000),F(389,1000),F(361,1000),F(79,10000)),
    (5,2,F(5,1000),F(385,1000),F(360,1000),F(78,10000))]:
    # Assume R_D<=R0. #134 forces r<rr (uniform with margin).
    assert R0<4*rr**3/logB(F(2))**2
    M=K0*(1-rr-w)-F(1,2)
    hd=F(937,1000); f=lambda t:t*t*(1-t)
    assert hd>F(2,3) and f(hd)<f(F(1,2))
    n=600;dt=(1-hd)/n
    debit=(f(hd)*M-dt*sum((f(hd)-f(hd+i*dt))*12/(A0-K1-B*(hd+i*dt)) for i in range(1,n+1)))/2
    assert debit>c0
    best=F(100);best_nodebit=F(100)
    for k,kk,p,t in base:
        g=(k-F(1,2)-h-marginal(kk,A0,B,h)-p-t-w*(kk-h))/l
        assert g>0
        best=min(best,4*g**3/(BUDGET-c0)**2)
        best_nodebit=min(best_nodebit,4*g**3/BUDGET**2)
    assert best>R0
    print("F" if A0==6 else "H++","w <=",float(w),"debit >",float(debit),
          "no-debit",float(best_nodebit),"conditional certificate",float(best), "target",float(R0))

# Exact algebra checks with arbitrary positive rational arm sizes.
rng=Random(527)
def pairs(a):
    return sum(x*y for i,x in enumerate(a) for y in a[i+1:])
def g3lo(t):
    return pairs(t)*(c if len(t)==3 else 1)
for _ in range(2500):
    rows=[]
    for j in range(rng.randrange(1,9)):
        d=rng.choice((2,3))
        t=sorted(F(rng.randrange(501,1001),1000) for _ in range(d))
        a=[F(rng.randrange(1,700),100) for _ in range(d)]
        x=sum(u**3/v for u,v in zip(t,a));r=pairs(a);g=g3lo(t)
        assert r*x*x>=4*g**3
        rows.append((r,x,g))
    assert sum(y[0] for y in rows)*sum(y[1] for y in rows)**2>=4*sum(y[2] for y in rows)**3
print("2500 mixed exact rational arm tests")

# Test on genuine arithmetic data without assuming the asymptotic hypotheses.
def spf(N):
    a=list(range(N+1))
    for p in range(2,isqrt(N)+1):
        if a[p]==p:
            for j in range(p*p,N+1,p):
                if a[j]==j:a[j]=p
    return a
def factor(x,a):
    f={}
    while x>1:
        p=a[x];f[p]=f.get(p,0)+1;x//=p
    return f
count=0; nonempty=0
for P in (101,503,1009,2003,5003):
    lo=int(P**(5/3))+2;hi=int(P**(12/7))-2;a=spf(hi)
    labels=[p for p in range(3,P+1,2) if a[p]==p];m=len(labels)
    maxscore=0
    for N in rng.sample(range(lo+(lo%2),hi,2),100):
        rows=[factor(N-p,a) for p in labels]
        ns=Counter(q for row in rows for q in row)
        powers=Counter((q,j) for row in rows for q,v in row.items() for j in range(1,v+1))
        R=X=G=0.
        for row in rows:
            if not all(powers[q,v]>=2 for q,v in row.items()):continue
            qs=sorted(q for q in row if q*q>P)
            if len(qs)<2:continue
            assert len(qs)<=3 and all(q<P and row[q]==1 and ns[q]>=2 for q in qs)
            t=[log(q)/log(P) for q in qs];b=[q*(ns[q]-1)/m for q in qs]
            x=sum(u**3/v for u,v in zip(t,b));r=pairs(b);g=pairs(t)/(len(t)-1)**(2/3)
            assert r*x*x+1e-10>=4*g**3
            R+=r/m;X+=x/m;G+=g/m
        if X>0:
            assert R*X*X+1e-10>=4*G**3
            nonempty+=1
        maxscore=max(maxscore,R);count+=1
    print("P",P,"sample max R_D",maxscore)
print("Genuine heights",count,"nonempty multi-deficient",nonempty)
