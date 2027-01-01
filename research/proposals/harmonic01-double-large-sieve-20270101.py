"""Exact finite algebra diagnostics, not a proof of BV or asymptotics.
t_p weights approximated by rationals in [0,1/2] solely for exact diagnostics.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import log, gcd, isqrt

def primes(n):
    a=bytearray(b"\x01")*(n+1); a[:2]=b"\x00\x00"
    for i in range(2,isqrt(n)+1):
        if a[i]: a[i*i:n+1:i]=b"\x00"*(((n-i*i)//i)+1)
    return [i for i in range(2,n+1) if a[i]]

def cp(p,k): return p-1 if k%p==0 else -1

checks=Counter()
for P in [101,257,1009,2003,4001]:
    allp=primes(P)
    assert allp[-1]==P
    ell=allp[1:]; m=len(ell)
    low=[p for p in ell if p*p<=P]
    t={p:F(int(10000*log(p)/log(P)),10000) for p in low}
    assert all(0<t[p]<=F(1,2) for p in low)
    pq=[(p,r) for i,p in enumerate(low) for r in low[i+1:]
              if (p*r)**2>P and (p*r)**100<=P**77]
    cnt={d:Counter(x%d for x in ell) for d in set(low+[p*r for p,r in pq])}
    co={d:sum(v*v for v in a.values()) for d,a in cnt.items()}
    for h in [1,2,3,30,P*P+1]:
        rows=[(p,r,p*r) for p,r in pq if gcd(p*r,h)==1]
        if not rows: continue
        Q=max(d for p,r,d in rows)  # integer actual max denominator
        bins=defaultdict(list)
        for p,r,d in rows:
            j=0
            while d*d>=P*4**(j+1): j+=1
            bins[j].append((p,r,d))
            assert P*4**j<=d*d<P*4**(j+1)
        J=1+max(bins)
        # Exact primitive energy from Ramanujan sums.
        energy={}
        for p,r,d in rows:
            s=F(d*co[d]-p*co[p]-r*co[r]+m*m,m*m)
            assert s>=0
            # Check direct correlation computation in smallest samples.
            if P<=257:
                direct=sum(cp(p,x-y)*cp(r,x-y) for x in ell for y in ell)
                assert s==F(direct,m*m)
                checks["direct_energy"]+=1
            energy[d]=s
            checks["ramanujan_energy"]+=1
        for j,rr in bins.items():
            assert sum(energy[d] for p,r,d in rr)<=F(5*P*4**j,m)
            norm=sum((t[p]*t[r]/d)**2*energy[d] for p,r,d in rr)
            assert norm<=F(5,16*m)
            checks["primal_bin"]+=1
        # Distinct transformed reduced fractions, exact circular spacing.
        frac=set()
        for p,r,d in rows:
            for a in range(1,d):
                if gcd(a,d)==1:
                    b=(h*a)%d
                    assert gcd(b,d)==1
                    f=(b,d)
                    assert f not in frac
                    frac.add(f)
                    checks["primitive_fractions"]+=1
        sf=sorted(F(a,d) for a,d in frac)
        if len(sf)>1:
            gap=min(sf[i+1]-sf[i] for i in range(len(sf)-1))
            gap=min(gap,1+sf[0]-sf[-1])
            assert gap>=F(1,Q*Q)
        # Progression stats. Real Z from arithmetic CRT (exact).
        M=P**2+13
        for H in ([7,73,1200] if P<=257 else [7,73]):
            var=F(0)
            for k in range(1,H+1):
                N=M+h*k
                X=F(0); C=F(0); E=F(0); Z=F(0)
                for p,r,d in rows:
                    w=t[p]*t[r]
                    ap=F(cnt[p][N%p],m); ar=F(cnt[r][N%r],m)
                    ad=F(cnt[d][N%d],m)
                    z=ad-ap/r-ar/p+F(1,d)
                    if k in (1,H):
                        q=sum(cp(p,N-x)*cp(r,N-x) for x in ell)
                        assert z==F(q,m*d)
                        checks["direct_CRT"]+=1
                    X+=w*ad; C+=w/d
                    E+=w*((ap-F(1,p))/r+(ar-F(1,r))/p)
                    Z+=w*z
                assert X==C+E+Z
                var+=Z*Z
                checks["progression_CRT"]+=1
            assert var<=F(5*J*(H+Q*Q),16*m)
            assert var<=F(5*H*J,4*m)+F(20*Q*Q,m)
            checks["dual_bounds"]+=2
        print("P",P,"h",h,"qmax",Q,"pairs",len(rows),"bins",J)
b=F(77,100); c=F(4911,100000)
C=F(1,16)-(1-b)**2/4
assert C==F(1971,40000)
assert C-c==F(33,200000)>F(8,100000)
assert F(5,3)-(2*b-1)==F(169,150)
low_b=F(76856,100000); high_b=F(76858,100000)
assert F(1,16)-(1-low_b)**2/4<c
assert F(1,16)-(1-high_b)**2/4>c
print("baseline",C,"margin",C-c,"beta* bracket",low_b,high_b)
print("all exact checks pass",dict(checks))

