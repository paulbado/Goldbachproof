"""Exact finite diagnostics of the rank cuts and sparse-height inequality.
No asymptotic or BadFamily existence test is claimed.
"""
from fractions import Fraction as F
from math import isqrt
from collections import Counter
from random import Random

def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))

def iprimes(n):
    return [p for p in range(3,n+1,2) if prime(p)]

# New chosen constants, no floating arithmetic.
eta_max=F(1,126)
gamma=F(1,100)
terminal=F(4,7)/(1-F(1,42))**2
assert terminal==F(7056,11767)
margin=F(2,3)-terminal-F(101,9900)
assert eta_max<gamma and margin>F(1,20)
constant=2*20*F(101624,100000)/(F(1,20)**2)
assert constant==F(406496,25) and constant<16300
print("terminal cap, discrepancy margin, count constant:",terminal,margin,constant)

cases=fail=highfail=cuts=highcuts=0
for P in iprimes(150):
    if P<11: continue
    Q=iprimes(P-1)
    p=Q[-1]
    for N in range(3*p+3,10*P+1,2):
        rho=lambda q:1+(N-1)%q
        if not prime(rho(p)) or rho(p)<3: continue
        cases+=1
        bad=[]
        for s in Q:
            cuts+=1
            high=2*s>P-3
            highcuts+=high
            direct=any((N-i)%q==0 for q in Q if q>=s for i in Q if i<=s)
            interval=any(q>=s and 3<=rho(q)<=s and prime(rho(q)) for q in Q)
            assert direct==interval
            if not direct: bad.append(s)
        # Descending minimum eligible positive remainder.
        lo=P+1
        scan=[]
        for q in reversed(Q):
            if rho(q)>=3 and prime(rho(q)): lo=min(lo,rho(q))
            if lo>q: scan.append(q)
        assert sorted(scan)==bad
        fail+=bool(bad)
        highfail+=any(2*s>P-3 for s in bad)
assert (cases,fail,highfail)==(2290,1186,401)
print("rank tests:",cases,fail,highfail,cuts,highcuts)

# Previous-only example: not a BadFamily.
P,p,s,N=103,101,97,404
assert [q for q in iprimes(P-1) if q>=s]==[97,101]
assert N%p==0 and N>=3*p+3 and N%2==0 and prime(N-3)
assert not any((N-i)%q==0 for q in (97,101) for i in iprimes(s))

# For eps=1/4, eta=1/224 exactly; U<q<=Q tested by powers.
# Exact rational weights w_q<=log_Y q; finite Cauchy applies to any such weights.
rng=Random(120101)
nr=collisions=terminal_rows=0
for Y in (100,257,1000,4001,10000):
    I=iprimes(Y)
    m=len(I)
    Q=[q for q in iprimes(Y) if q**100>Y and q**224<=Y**223]
    w={q:F(max(k for k in range(65) if Y**k<=q**64),64) for q in Q}
    c={q:Counter(i%q for i in I) for q in Q}
    A=sum((w[q]/q)*(F(q*sum(v*v for v in c[q].values()),m*m)-1) for q in Q)
    D=sum(w.values())
    assert A>=0
    for _ in range(3):
        E=sorted(set(2*rng.randrange(Y*Y//4,Y*Y//2) for _ in range(23)))
        h=len(E)
        zsum=sum(w[q]*(F(c[q].get(N%q,0),m)-F(1,q)) for q in Q for N in E)
        v={q:Counter(N%q for N in E) for q in Q}
        B=sum(w[q]*F(q*sum(x*x for x in v[q].values())-h*h,q) for q in Q)
        assert zsum*zsum<=A*B
        literal=sum(w[q] for q in Q for N in E for M in E if (N-M)%q==0)
        assert B<=literal<=h*D+3*h*(h-1)
        for j,N in enumerate(E):
            for M in E[:j]:
                # Integer product check: weighted prime divisors fit the difference.
                k=sum(int(64*w[q]) for q in Q if (N-M)%q==0)
                assert Y**k<=abs(N-M)**64
                collisions+=1
            # Moving-radius terminal cofactor identity and uniqueness, if Q^2>N.
            qterm=[q for q in iprimes(2*Y) if q**224>Y**223]
            if qterm and qterm[0]**2>N:
                for i in I:
                    qq=[q for q in qterm if (N-i)%q==0]
                    assert len(qq)<=1
                    if qq:
                        q=qq[0]; b=(N-i)//q
                        assert 2*Y*b>=N-Y
                        assert b**224*Y**223<N**224
                    terminal_rows+=1
        nr+=1
print("spectral, collision, terminal-row tests:",nr,collisions,terminal_rows)
