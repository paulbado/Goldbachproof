"""Rational interval certificate for the seven-factor marginal obstruction.
No solver, data files, or floating-point assertions are needed.
"""
from fractions import Fraction as Q
from collections import Counter
from math import factorial
def logs(x):
    assert 1<=x<=2
    v=(x-1)/(x+1)
    terms=24
    lo=2*sum((v**(2*j+1)/Q(2*j+1) for j in range(terms)),Q(0))
    return lo,lo+2*v**(2*terms+1)/((2*terms+1)*(1-v*v))
def exp_lo(x):
    return sum((x**j/Q(factorial(j)) for j in range(21)),Q(0))
H=sum((Q(1,k) for k in range(1,101)),Q(0))
glo=H-6*logs(Q(2))[1]-logs(Q(25,16))[1]-Q(1,200)
ghi=H-6*logs(Q(2))[0]-logs(Q(25,16))[0]-Q(1,200)+Q(1,120000)
x=2*ghi
assert 8*exp_lo(2*glo)>Q(2535,100)
assert 8*(exp_lo(x)+x**21/Q(factorial(21))/(1-x/22))<Q(254,10)
def I_bounds(t):
    if t<=2:return Q(0),Q(0)
    l,h=logs(t/2)
    c=4/t-2/t**2-Q(3,2)
    return l+c,h+c
def interval(i):
    return max(Q(1,17),Q(i,100)),Q(i+1,100)
def mass(i,end):
    a,b=interval(i)
    return 2*logs(b/a)[end]
def F_lower(s):
    t=min(s,Q(4))
    return Q(2535,100)/(s*s*(1-2*I_bounds(t)[0]))
# Masses in millionths. Two variables are solved exactly below.
weights={
    (6, 15, 37, 40): 58227,
    (6, 17, 37, 38): 70449,
    (6, 22, 31, 39): 79678,
    (7, 13, 38, 40): 55672,
    (7, 16, 34, 41): 61557,
    (7, 18, 32, 41): 98646,
    (7, 20, 31, 40): 20521,
    (7, 26, 28, 37): 872,
    (7, 30, 30, 31): 7732,
    (8, 10, 40, 40): 66468,
    (8, 13, 37, 40): 16531,
    (8, 21, 29, 40): 13633,
    (8, 25, 30, 35): 96691,
    (11, 11, 36, 40): 3049,
    (11, 20, 26, 41): 72812,
    (11, 23, 23, 41): 37085,
    (11, 27, 27, 33): 47336,
    (12, 21, 28, 37): 22022,
    (13, 17, 33, 35): 38440,
    (13, 21, 28, 36): 21861,
    (13, 23, 31, 31): 7496,
    (15, 21, 27, 35): 9847,
    (16, 21, 26, 35): 21728,
}
def nlow(t):return sum(i<25 for i in t)
fixed={t:Q(v,10**6) for t,v in weights.items()}
left=1-sum(fixed.values())
def solve(end):
    target=sum(mass(i,end) for i in range(5,24))+mass(24,end)/2-1
    first=target-sum(nlow(t)*v for t,v in fixed.items())-left
    return first,left-first
lo,hi=solve(0),solve(1)
assert lo[0]>0 and hi[1]>0
up=dict(fixed);down=dict(fixed)
up[(6,14,37,41)],up[(6,28,28,36)]=hi[0],lo[1]
down[(6,14,37,41)],down[(6,28,28,36)]=lo[0],hi[1]
def totals(w):
    c=Counter()
    for t,p in w.items():
        assert sum(t)==98 and min(t)>=6 and max(t)<50 and 24 not in t
        for i in t:c[i]+=p
    return c
Cmax,Cmin=totals(up),totals(down)
# On the low bins the residual density is 2/t - C_i / width.
high=Counter()
low_slack=[]
for i in range(5,25):
    a,b=interval(i)
    low_slack.append(1-Cmax[i]*b/(2*(b-a)))
    assert low_slack[-1]>Q(19,1000)
    r=mass(i,1)-Cmin[i]
    if i==24:continue # both coordinates low in this triple
    branches=[(43,1)] if i==5 else ([(41,Q(1,4)),(42,Q(3,4))] if i==6 else [(48-i,1)])
    for j,prob in branches:
        assert j>=25 and b+interval(j)[1]<=Q(1,2)
        high[j]+=r*prob
ratios=[]
for j in range(25,50):
    a,b=interval(j)
    s=17*(Q(1,2)-a)
    cap=2*(b-a)/b*min(Q(89,10),F_lower(s))
    assert cap>0
    ratios.append((float((Cmax[j]+high[j])/cap),j))
    assert (Cmax[j]+high[j])<Q(802,1000)*cap
print("two solved weights",float(lo[0]),float(hi[1]))
print("minimum relative low slack",float(min(low_slack)),"max high ratio",max(ratios))
# Independent same-side prime-pair test, bins 7 and 18. s=3.893.
s=17*(Q(499,1000)-Q(27,100))
assert 2<s<4
upper=2*logs(Q(8,7))[1]*logs(Q(19,18))[1]*Q(254,10)/(s*s*(1-2*I_bounds(s)[1]))
witness=sum(p*t.count(7)*t.count(18) for t,p in down.items())
assert upper<Q(27597175,10**9) and witness==Q(98646,10**6)
print("same-side pair",float(witness),"upper",float(upper),"separation",float(witness-upper))


# A second probability law with identical one-prime marginals.
# Each amount below is a signed change in units of 1/34,000,000.
trade={
    (6, 15, 37, 40): -68757,
    (6, 17, 37, 38): -600654,
    (7, 13, 38, 40): 600654,
    (7, 18, 32, 41): -3353964,
    (7, 20, 31, 40): 475674,
    (7, 26, 28, 37): 948896,
    (7, 30, 30, 31): 34054,
    (8, 10, 40, 40): -703465,
    (8, 13, 37, 40): -75089,
    (8, 25, 30, 35): -68108,
    (11, 11, 36, 40): 474448,
    (11, 20, 26, 41): -475674,
    (11, 23, 23, 41): 127432,
    (11, 27, 27, 33): -600654,
    (12, 21, 28, 37): -205622,
    (13, 17, 33, 35): 472573,
    (13, 21, 28, 36): -743274,
    (13, 23, 31, 31): -254864,
    (15, 21, 27, 35): 68757,
    (16, 21, 26, 35): -473222,
    (6, 10, 41, 41): 669411,
    (7, 17, 33, 41): 128081,
    (7, 25, 25, 41): 34054,
    (7, 27, 32, 32): 1132551,
    (8, 8, 41, 41): 423331,
    (10, 10, 37, 41): 1226,
    (10, 16, 36, 36): 31602,
    (12, 18, 32, 36): 205622,
    (16, 18, 32, 32): 441620,
    (18, 18, 21, 41): 1353361,
}
assert sum(trade.values())==0
assert all(sum(t.count(i)*x for t,x in trade.items())==0 for i in range(50))
changed=down.copy()
for t,x in trade.items():
    assert len(t)==4 and sum(t)==98 and min(t)>=6 and max(t)<=41
    assert 24 not in t
    changed[t]=changed.get(t,Q(0))+Q(x,34000000)
    assert changed[t]>=0
assert totals(changed)==Cmin
assert sum(p*t.count(7)*t.count(18) for t,p in changed.items())==0
print('trade verified, attainable pair range includes [0, 0.098646]')

# Finite diagnostic on true squarefree rows. Exact primality and factorization
# via trial primes / sieve. Log-bin comparisons use integer powers.
from math import isqrt,log
from bisect import bisect_right
LIMIT=1200000
spf=list(range(LIMIT+1))
for p in range(2,isqrt(LIMIT)+1):
    if spf[p]==p:
        for j in range(p*p,LIMIT+1,p):
            if spf[j]==j:spf[j]=p
pr=[p for p in range(2,LIMIT+1) if spf[p]==p]
def fac(n):
    fs=[]
    while n>1:
        p=spf[n]
        fs.append(p)
        n//=p
    return fs
hist=Counter()
for N in range(25000,LIMIT+1,110):
    for m in (3,7):
        if N%m==0:continue
        H=int(N/log(N)**3)
        for ell in pr[bisect_right(pr,H/2):bisect_right(pr,H)]:
            if ell%m!=N%m:continue
            q=(N-ell)//m
            r=N-q
            f,g=fac(q),fac(r)
            fs=[ell]+f+g
            if len(set(fs))!=len(fs) or any(p**17<2*N for p in f+g):continue
            hist["rows"]+=1
            for side,n in ((f,q),(g,r)):
                a=[p for p in side if N**7<p**100<=N**8]
                b=[p for p in side if N**18<p**100<=N**19]
                hist["same_side"]+=len(a)*len(b)
                for p in a:
                    for v in b:
                        assert (p*v)**100<=N**27
                        assert (ell-(N if n==q else (1-m)*N))%(p*v)==0
            if sorted((len(f),len(g)))==[3,4]:
                hist["3+4"]+=1
print("finite diagnostic",dict(hist))
