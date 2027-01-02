"""Exact rational constants and finite algebra checks for cycle18 tilted reciprocal cap."""
from fractions import Fraction as F
import random

def logs(x):
    """Bound natural log(x) for x >= 1 by finite positive series and geometric tail."""
    assert x>=1
    u=1-1/x
    m=48
    lo=sum(u**k/k for k in range(1,m+1))
    return lo, lo+u**(m+1)/((m+1)*(1-u))

def integral_upper(t, z):
    assert t>2 and z>=0
    return logs((1+t*z)/(1+2*z))[1]/(t/2-1)

# beta, eta, t_triple, strict improved triple constant
triples=[
(".03",".0815","10",".080"),
(".05",".038","11.5",".0054"),
(".06",".0155","13",".000193"),
(".065",".004","13.5",".000000966"),
]
for data in triples:
    beta,eta,t,target=map(F,data)
    S=F(".18")-beta; f=1+t*S/3
    H=F(".287")-2*logs(1/(1-2*beta))[1]
    assert H>2*eta
    cap=f*integral_upper(t,S)
    lower=27*eta**4/cap**3
    assert lower>target, (data,float(lower))
    print("TRIPLE",float(beta),"R_eff <=",float(cap),"B lower",float(lower),"target",float(target))
# beta, t, mu_D, mu_T, strict mixed lower
mixed=[
(".05","2.5",".0735",".0829",".00346"),
(".06","11",".02755",".04310",".000195"),
(".065","13.5",".00607",".01572",".00000248"),
(".0665","13.5",".000767",".003959",".00000000697"),
]
for data in mixed:
    beta,t,muD,muT,target=map(F,data)
    S=F(".18")-beta; f=1+t*S/3
    H=F(".287")-2*logs(1/(1-2*beta))[1]
    lam=max(1/(27*muD**2),1/(256*muT**3))
    z=min(S,max(F(0),(muT*f/muD-1)/t))
    cost=muD*logs(F(2))[1]+muT*f*integral_upper(t,z)-muD*logs(1+2*z)[0]
    lower=(H-cost)/lam
    assert lower>target, (data,float(lower))
    print("MIXED",float(beta),"cut",float(z),"lower",float(lower),"target",float(target))
# Direct exact weighted AMGM/proportional-charge regressions.
rng=random.Random(1802)
for _ in range(750):
    S=F(rng.randint(1,20),100)
    t=F(rng.randint(1,100),10)
    tau=[F(rng.randint(1,100),100) for _ in range(3)]
    tau=[z*S/sum(tau) for z in tau]
    tau=[z*F(rng.randint(1,100),100) for z in tau]
    assert sum(tau)<=S
    w=[(1+t*S/3)/(1+t*z) for z in tau]
    x=[F(rng.randint(1,50),rng.randint(1,50)) for _ in range(3)]
    wp=w[0]*w[1]*w[2]
    assert wp>=1
    s=sum(wj/xj for wj,xj in zip(w,x))
    assert x[0]*x[1]*x[2]*s**3>=27
print("PASS 750 exact finite tests; not proof of an asymptotic.")
