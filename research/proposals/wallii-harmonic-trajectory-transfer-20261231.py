#!/usr/bin/env python3
"""Rational certification of the negative-moment trajectory transfer."""
from fractions import Fraction as F
from math import factorial
K=F(5,3); h=F(1,2); A=F(374,1000); B=F(49,100); u=h-A;t=2*u
C0=F(161,1161); e=F(24,10000); D=F(12,1000)
# Recheck the rational logarithm endpoint required from prior certificate.
z=(B/A-1)/(B/A+1)
Lhi=2*sum(z**(2*k+1)/F(2*k+1) for k in range(32))+2*z**65/(65*(1-z*z))
# Proven exact outward bounds from dd38ea1 / 94e1d9f (same d(y)).
Mlo=F("0.00318736976859"); Hhi=F("0.00078353235981")
# E28 for larger e is at most the validated old e=.0001 upper bound.
f=A*(Mlo-D*C0-Hhi-e*Lhi)/(2*u)-F("0.000000893392")
assert f>F("0.0001347")
# For rational x>0 enclose x^(5/8) to 10^-12 by integer powers.
def power58(x):
    x=F(x); den=10**12
    rhs=x.numerator**5*den**8
    q=x.denominator**5
    lo=0;hi=den
    while hi**8*q<=rhs:hi*=2
    while hi-lo>1:
        m=(hi+lo)//2
        if m**8*q<=rhs:lo=m
        else:hi=m
    assert lo**8*q<=rhs<hi**8*q
    return F(lo,den),F(hi,den)
Kp=power58(K)[1]; ep=power58(1/e)[1]; up=power58(1/u)[0]
I=(ep-up)*F(8,5)
# Nonnegative measure nu_k=Delta_k/k!, restricted to e<=x<=u, sum<=t.
# q=k! product(x_i)/K^(k+1).  Integral q^(-5/8) dnu ≤ M.
M=F(0)
for k in range(1,28):
    fact=factorial(k)
    lp=power58(fact)[0]
    term=(Kp*I)**k/(fact*lp)
    M+=term
M*=(K-h)*Kp
assert M<F(34500000000)
# Holder: P^5 >= F^13/M^8.  Test a simple exact lower target.
for target in [F(1,10**27),F(11,10**28)]:
    assert f**13>target**5*M**8
print("F lower",float(f),"negative moment upper",float(M))
print("P(C,R<=.252) > 1.1e-27 (exact)")

# Stronger exact cutoff: under reciprocal mass, log(x_i/e) is Lebesgue.
# Use a log-simplex intersected with the full cube, no unverified numerical CDF.
from math import comb
def log1to2(x):
    assert 1<=x<=2
    z=(x-1)/(x+1);lo=2*sum(z**(2*k+1)/F(2*k+1) for k in range(32))
    return lo,lo+2*z**65/(65*(1-z*z))
def log_pos_upper(x):
    assert x>=1
    j=0
    while x>2: x/=2;j+=1
    return log1to2(x)[1]+j*log1to2(F(2))[1]
def up_grid(x,d=10**15):
    return F(-(-x.numerator*d//x.denominator),d)
e=F(235,100000)
f=A*(Mlo-D*C0-Hhi-e*Lhi)/(2*u)-F("0.000000893392")
q0=F(27,10**23)
Lu=up_grid(log_pos_upper(u/e))
tail=F(0)
for k in range(1,28):
    qmin=F(factorial(k))*e**k/K**(k+1)
    if qmin>=q0:continue
    au=up_grid(log_pos_upper(q0/qmin))
    if au>=k*Lu:
        vol=Lu**k
    else:
        vol=sum((-1)**j*comb(k,j)*max(F(0),au-j*Lu)**k for j in range(k+1))/factorial(k)
    assert vol>=0
    tail+=(K-h)*vol/factorial(k)
assert tail<f
bound=q0*(f-tail)
print("Cube volume tail upper",float(tail),"F lower",float(f),"path mass lower",float(bound))
assert bound>F(15,10**27)
