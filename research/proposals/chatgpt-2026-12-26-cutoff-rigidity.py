"""Rational bounds for the cutoff-rigidity reduction, and finite identity checks."""
from fractions import Fraction as F
from math import factorial

def log_unit_upper(x, n=22):
    assert 1 <= x <= 2
    z=(x-1)/(x+1)
    return 2*sum((z**(2*j+1)/F(2*j+1) for j in range(n)),F(0)) + 2*z**(2*n+1)/((2*n+1)*(1-z*z))

LOG2=log_unit_upper(F(2))
def log_upper(x):
    assert x>=1
    k=0
    while x>=2:
        x/=2
        k+=1
    return k*LOG2+log_unit_upper(x)

def round_up(x, scale=10**12):
    y=x*scale
    return F((y.numerator+y.denominator-1)//y.denominator,scale)

tau=F(1,10000)
slack=F(1,20000)
Kmax=F(1667,1000)
lo=tau-slack
hi=F(1,2)-tau-slack
s=9
rho=F(1,factorial(s-1))
err=2*rho*log_upper(hi/lo)
assert err<F(46,100000)
# Tail sum for Omega>=32, using j/(j-1)! A^(j-1) and a geometric majorant.
j=32
def tail_at(a):
    A=round_up(log_upper(F(s)/a),10**9)
    r=(j+1)*A/j**2
    assert r<1
    return j*A**(j-1)/factorial(j-1)/(1-r)

# Rational geometric partition rounded down in units of 1e-12.
scale=10**12
a=int(lo*scale); end=int(hi*scale)
tail=F(0); cells=0
while a<end:
    b=min(end,101*a//100)
    assert b>a
    tail+=round_up(F(b-a,scale)*tail_at(F(a,scale)),10**15)
    a=b; cells+=1
assert tail<F(72,100000)
bottom=2*log_upper(F(1,2)/(F(1,2)-tau))
top=8*tau/((2-Kmax)*(2-Kmax-tau))
assert bottom<F(401,10**6)
assert top<F(7217,10**6)
width=F(1,2)-2*tau
budget=width+err+tail+bottom+top
assert budget<F(50866,100000)
assert F(7,6)-budget>F(658,1000)
assert 2*err<F(92,100000)
# A larger finite truncation gives a two-sided bound, even for actual tails.
j_full=46
A=round_up(log_upper(F(s)/lo),10**9)
B_full=j_full*A**(j_full-1)/factorial(j_full-1)/(1-(j_full+1)*A/j_full**2)
actual_tail=Kmax*B_full
assert actual_tail<F(5,10**6)
assert err+actual_tail<F(462,10**6)
assert F(7,6)-(width+err+actual_tail+bottom+top)>F(6587,10000)
print("actual tail Omega>=46",f"{float(actual_tail):.12f}")
print("cells",cells)
for k,v in (("sieve error",err),("tail",tail),("bottom",bottom),("top",top),
            ("budget",budget),("necessary deficit",F(7,6)-budget)):
    print(k, f"{float(v):.12f}")

# Finite tests: the exact discrepancy identity for weighted congruences
# (use rational weights instead of log q), and the count error <= 1.
def primes(n):
    return [x for x in range(2,n+1) if all(x%d for d in range(2,int(x**.5)+1))]
def omega_lp(n):
    if n==1:return 0,n+1
    k=0; lp=n; m=n
    for p in primes(int(n**.5)+1):
        while m%p==0:
            lp=min(lp,p); m//=p; k+=1
    if m>1:lp=min(lp,m); k+=1
    return k,lp
checks=0
for P in [101,211,503]:
    labels=list(range(1,P+1,2))
    meta={n:omega_lp(n) for n in labels}
    qs=[q for q in primes(P) if q*q>P]
    for N in range(2*P,2*P+80,2):
        for z in [3,5,7,11]:
            R=[n for n in labels if n==1 or meta[n][1]>z]
            C=[n for n in R if meta[n][0]>=2]
            T=[n for n in R if meta[n][0]==1]
            w=sum((F(1,q) for q in qs),F(0))
            incidence=lambda B:sum(sum((N-n)%q==0 for n in B) for q in qs)
            sr=incidence(R)-w*len(R)
            deficit=w*len(C)-incidence(C)
            prime=incidence(T)-w*len(T)
            assert sr==prime-deficit+incidence([1])-w
            for q in qs:
                for d in [1,3,5,7,9]:
                    if q<=d or q%d==0:continue
                    count=sum(n%d==0 and (N-n)%q==0 for n in labels)
                    assert abs(F(count)-F(P,2*q*d))<=1
                    checks+=1
print("finite congruence checks",checks)
