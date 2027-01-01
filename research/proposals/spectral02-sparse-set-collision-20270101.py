"""Exact diagnostics for weighted sparse-set collision and Cauchy bound.
Weights are rational lower approximations to log_P p, or signed variants;
the analytic estimates hold for actual logs. No finite check proves F/BV.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import isqrt
from random import Random

def primes(n):
    a=bytearray(b"\x01")*(n+1); a[:2]=b"\x00\x00"
    for i in range(2,isqrt(n)+1):
        if a[i]: a[i*i:n+1:i]=b"\x00"*(((n-i*i)//i)+1)
    return [i for i in range(2,n+1) if a[i]]

def collision(E, q, signs=None):
    if signs is None:
        cnt=Counter(x%q for x in E)
    else:
        cnt=Counter()
        for x,s in zip(E,signs): cnt[x%q]+=s
    return sum(v*v for v in cnt.values())

def c_energy(E,p,r,signs=None):
    d=p*r
    n=len(E) if signs is None else sum(signs)
    return d*collision(E,d,signs)-p*collision(E,p,signs)-r*collision(E,r,signs)+n*n

rng=Random(2027010102)
counts=Counter()
for P in [101,257,1009,2003,4001,10007]:
    pp=primes(P); assert pp[-1]==P
    ell=pp[1:]; m=len(ell)
    low=[p for p in ell if p*p<=P]
    # Exact by comparison of integers (no floating-point log).
    t={p:F(max(k for k in range(51) if P**k<=p**100),100) for p in low}
    assert all(0<t[p]<=F(1,2) for p in low)
    rows=[(p,r,p*r) for i,p in enumerate(low) for r in low[i+1:]
          if (p*r)**2>P and (p*r)**100<=P**77]
    if not rows: continue
    Q=max(d for p,r,d in rows)
    freq={d:Counter(x%d for x in ell) for d in set(low+[d for p,r,d in rows])}
    s2={d:F(c_energy(ell,p,r),m*m) for p,r,d in rows}
    assert all(v>=0 for v in s2.values())
    bins=defaultdict(list)
    for p,r,d in rows:
        j=0
        while d*d>=P*4**(j+1): j+=1
        assert P*4**j<=d*d<P*4**(j+1)
        bins[j].append((p,r,d))
    for j,rr in bins.items():
        assert sum(s2[d] for p,r,d in rr)<=F(5*P*4**j,m)
        counts["primal_dyad"]+=1
    weights=[
      {d:t[p]*t[r] for p,r,d in rows},
      {d:(-1 if i%2 else 1)*t[p]*t[r] for i,(p,r,d) in enumerate(rows)},
      {d:t[p]*t[r] if (p+r)%3 else F(0) for p,r,d in rows},
    ]
    # Sets in |N|≤P², including malicious concentration in a fixed class mod d.
    sets=[list(range(2,132,2)),list(range(-50,52,2)),
          rng.sample(list(range(2,2*P,2)),min(40,P-1)),
          [2*k*rows[0][2] for k in range(1,min(40,P*P//(2*rows[0][2]))+1)],
          [2*k*rows[-1][2] for k in range(1,min(40,P*P//(2*rows[-1][2]))+1)],
          [2],[]]
    for wd in weights:
        A=sum(abs(wd[d])/d*s2[d] for p,r,d in rows)
        D0=sum(abs(w) for w in wd.values())
        assert A<=F(5*Q,2*m)
        counts["weighted_primal_total"]+=1
        for EE in sets:
            e=len(EE); assert len(set(EE))==e
            assert all(abs(n)<=P*P for n in EE)
            z=[]
            for n in EE:
                val=sum(wd[d]*(F(freq[d][n%d],m)-F(freq[p][n%p],m*r)
                      -F(freq[r][n%r],m*p)+F(1,d)) for p,r,d in rows)
                z.append(val)
            sig=[1 if v>=0 else -1 for v in z]
            Bp=sum(abs(wd[d])/d*c_energy(EE,p,r,sig) for p,r,d in rows)
            assert Bp>=0 and sum(abs(v) for v in z)**2<=A*Bp
            counts["signed_Cauchy"]+=1
            Ball=sum(abs(wd[d])*collision(EE,d) for p,r,d in rows)
            off=F(0)
            for i,n in enumerate(EE):
                for u in EE[i+1:]:
                    delta=abs(n-u)
                    cost=sum(abs(wd[d]) for p,r,d in rows if delta%d==0)
                    # <= (B+1)^2/2 with B=2, including differences 2 P²;
                    # exact t lower approximations certify stronger per-difference log bound.
                    ts=sum(t[p] for p in low if delta%p==0)
                    assert cost<=ts*ts/2<=F(9,2)
                    # Verify product inequality giving log_P delta >= sum rational t.
                    exponents=100*ts
                    assert exponents.denominator==1 and P**exponents.numerator<=delta**100
                    off+=2*cost
                    counts["difference_kernel"]+=1
            assert Ball==e*D0+off
            assert Bp<=Ball<=e*D0+e*(e-1)*F(9,2)
            counts["collision_identity_and_bound"]+=1
            if e:
                delta0=min(abs(v) for v in z)
                assert (delta0*e)**2<=A*(e*D0+e*(e-1)*F(9,2))
                counts["finite_cardinal_inequality"]+=1
                if delta0 and A*F(9,2)<=delta0**2/2:
                    assert e<=2*A*D0/delta0**2
                    counts["finite_absorption_check"]+=1
    print("P",P,"m",m,"pairs",len(rows),"qmax",Q,"height sets",len(sets))
# Scope and margin checks
beta=F(77,100); c=F(4911,100000)
assert F(1,16)-(1-beta)**2/4-c==F(33,200000)>F(8,100000)
assert 2*beta-1==F(54,100)
assert F(749,1000)-F(1,2)==F(249,1000)
assert F(809,1000)-F(56,75)<F(249,2000)
assert F(136068,100000000)-F(133214,100000000)>F(14,1000000)
assert 2*F(809,1000)-1==F(618,1000)
print("all exact checks passed",dict(counts))

# Moving-radius transfer (4): use a common exact rational approximation to
# log_2 p, then normalize by the corresponding radius preserving scaling.
def l2rat(n):
    # floor(100 log_2 n)/100, exact integer comparison.
    return F((n**100).bit_length()-1,100)
rchecks=Counter()
allpr=primes(6007)
for P0,P1 in [(101,103),(257,263),(1009,1031),(4001,4021),(5003,6007)]:
    assert P0 in allpr and P1 in allpr
    lp0,lp1=l2rat(P0),l2rat(P1)
    e0=[p for p in allpr if 2<p<=P0]; e1=[p for p in allpr if 2<p<=P1]
    low0=[p for p in e0 if p*p<=P0]; low1=[p for p in e1 if p*p<=P1]
    d0=[(p,r,p*r) for i,p in enumerate(low0) for r in low0[i+1:] if (p*r)**2>P0]
    d1=[(p,r,p*r) for i,p in enumerate(low1) for r in low1[i+1:] if (p*r)**2>P1]
    rc0={d:Counter(n%d for n in e0) for p,r,d in d0}
    rc1={d:Counter(n%d for n in e1) for p,r,d in d1}
    for N in [2,4,6,2*P0,2*P1,2*P0*P1]+[2*rng.randrange(1,P1*P1) for _ in range(40)]:
        # d in shell are allowed at P0 but not at P1.
        shell=sum(l2rat(p)*l2rat(r)*rc0[d][N%d] for p,r,d in d0 if d*d<=P1)/(lp0**2*len(e0))
        X0=sum(l2rat(p)*l2rat(r)*rc0[d][N%d] for p,r,d in d0)/(lp0**2*len(e0))
        X1=sum(l2rat(p)*l2rat(r)*rc1[d][N%d] for p,r,d in d1)/(lp1**2*len(e1))
        assert X0<=F(len(e1),len(e0))*(lp1/lp0)**2*X1+shell
        rchecks["moving_radius_inequality"]+=1
        from math import gcd
        for p,r,d in d0:
            if d*d<=P1 and gcd(N,d)>1:
                assert rc0[d][N%d]<=2
                rchecks["nonreduced_shell"]+=1
assert (1+F(1,1000))*F(4911,100000)<F(4920,100000)<F(1971,40000)
assert F(3,5)*(2*F(77,100)-1)==F(324,1000)
print("moving-radius exact checks passed",dict(rchecks))
