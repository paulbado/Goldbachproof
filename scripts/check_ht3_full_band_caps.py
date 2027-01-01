"""Exact HT3 full-band and D26 continuous-cap Riemann upper certificates."""
from fractions import Fraction as F
from math import ceil
S0, S1, E = F(1295,1000), F(1414,1000), F(1,100000)
SCALE = 10**14

def caps(k):
    high=2/(1-k/2-2*E)
    low=2/((9-5*k)/8-9*E/4)
    return high,low,k-1+2*E

def full(k):
    high,low,t0=caps(k)
    step=F(1,2000)
    total=small=0
    for i in range(414):
        u=F(1,2)+i*step
        for j in range(238):
            s=S0+j*step
            if s+step <= 2*u:
                continue
            area=ceil(SCALE*step**2/(u*(s-u)))
            total+=area
            if s-u-step < t0:
                small+=area
    return high*F(total,SCALE)+(low-high)*F(small,SCALE)

def d26(k):
    high,low,t0=caps(k)
    u0=F(501,1000)
    step=F(1,1000)
    total=small=0
    a=S0-t0
    for i in range(146):
        u=u0+i*step
        for j in range(119):
            s=S0+j*step
            total+=ceil(SCALE*step**2/(u*(s-u)))
        # Every point of the low triangle satisfies s < u+t0 <= 1.32702 < S1.
        area=(max(F(0),u+step-a)**2-max(F(0),u-a)**2)/2
        small+=ceil(SCALE*area/(u*(S0-u)))
    return high*F(total,SCALE)+(low-high)*F(small,SCALE)

for k,fc,fw,dc in [(F(5,3),576,815,474),
                   (F(1667,1000),577,816,475),
                   (F(42,25),625,884,506)]:
    f,d=full(k),d26(k)
    print("K endpoint",k,"full upper",float(f),"log upper",float(S1*f),
          "D26 upper",float(d))
    assert f<F(fc,1000) and S1*f<F(fw,1000)
    assert d<F(dc,1000)
