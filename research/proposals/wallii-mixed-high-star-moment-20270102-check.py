"""Exact-rational certificates for mixed exact-double/triple star transfer."""
from fractions import Fraction as Q
from random import Random
from math import prod

def F(x): return Q(str(x))

def minus_log_upper(x, n=18):
    assert 0 <= x < 1
    return sum((x**j/j for j in range(1,n+1)),Q(0)) + x**(n+1)/((n+1)*(1-x))

def log1p_upper(x, n=19):
    assert 0 <= x <= 1 and n%2==1
    return sum(((-1)**(j+1)*x**j/j for j in range(1,n+1)), Q(0))

# log 2 = -log(1/2) with positive tail bound.
R=F(.6932)
assert minus_log_upper(Q(1,2)) < R
data = [
    (F(.03),F(.0815),F(.0045),F(.0659)),
    (F(.05),F(.038),F(.00045),F(.0045)),
    (F(.06),F(.0155),F(.00003),F(.00015)),
    (F(.065),F(.004),F(.00000053),F(.00000077)),
]
a=Q(81,512); b=Q(9,64)
lam=1/(12*a*a); mu=2*a/3
assert lam==1/(108*b**3) and mu==3*b/4
for beta,eta,cd,ct in data:
    h=F(.287)-2*minus_log_upper(2*beta)
    rt=log1p_upper(2*(F(.68)-beta)-1)
    assert h>2*eta
    assert 4*eta**3/R**2>cd
    assert 27*eta**4/rt**3>ct
    print('beta=',float(beta),'h_lower=',float(h),'D=',float(4*eta**3/R**2),'T=',float(27*eta**4/rt**3),'A+B lower=',float((h-mu*R)/lam))
    if beta==F(.03): assert (h-mu*R)/lam>F(.027)
    if beta==F(.05): assert (h-mu*R)/lam>F(.0009)
    md,mt,claimed = {
        F(.03):(F(.157),F(.157),F(.0362)),
        F(.05):(F(.0731),F(.0826),F(.00337)),
        F(.06):(F(.0266),F(.0421),F(.000182)),
        F(.065):(F(.006),F(.0156),F(.00000226))
    }[beta]
    lam2=max(1/(27*md**2),1/(256*mt**3))
    lower=(h-md*R-max(mt-md,Q(0))*rt)/lam2
    assert lower>claimed
    print('  sharp mixed lower=',float(lower))

# Regression of finite all-row product lower bound at arbitrary positive rational degrees.
rng=Random(20270102)
for t in [2,3]:
    for trial in range(250):
        h=rng.randint(1,20)
        rows=[[Q(rng.randint(1,100),rng.randint(1,100)) for _ in range(t)] for _ in range(h)]
        A=sum((prod(row) for row in rows),Q(0))
        S=sum((1/x for row in rows for x in row),Q(0))
        assert A*S**t>=t**t*h**(t+1)

# Mixed tangent transfer for finite weighted models normalized by an integer m.
for trial in range(250):
    d=rng.randint(1,20); c=rng.randint(1,20); m=rng.randint(d+c,d+c+20)
    D=[[Q(rng.randint(1,40),rng.randint(1,40)) for _ in range(2)] for _ in range(d)]
    T=[[Q(rng.randint(1,40),rng.randint(1,40)) for _ in range(3)] for _ in range(c)]
    A=sum((prod(row) for row in D),Q(0))/m
    B=sum((prod(row) for row in T),Q(0))/m
    u=sum((1/x for row in D for x in row),Q(0))/m
    v=sum((1/x for row in T for x in row),Q(0))/m
    assert Q(d+c,m)<=lam*(A+B)+mu*(u+v)
print('PASS: fixed constants + 750 finite exact-rational regressions (not proof of asymptotics)')
