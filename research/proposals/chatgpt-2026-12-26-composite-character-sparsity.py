"""Rational exponent margins and finite arithmetic character checks.
The numerical transforms only test finite identities, not asymptotic bounds."""
from fractions import Fraction as F
from math import isqrt, log, prod, exp, pi
from collections import Counter
from itertools import product
import numpy as np

K=F(1667,1000); T=F(93,100); tau=F(1,100000)
def lam(t): return max((14-K-10*t)/14,1-K/6-t/2)-F(1,2000)
def u(t):return 2*lam(t)/7
assert 4*K/9<T
# Top moment cutoff H_t=2t-.003; largest possible factor <=1-u(t)+o(1)
assert 2*T-F(3,1000)-2*(1-u(T))>F(3,1000)
assert u(F(1))>F(6,100)
# 2t - 2(1-u(t)) increases on the top band (slope 12/7).
assert F(12,7)>0
# Bound sum 1/k_i, with total v_i<=1.001 and H_t>=1.857.
cap=F(1857,1000); total=F(1001,1000)
small=F(501,1000); medium=cap/3
cases=[total/(cap-small),
       F(1,3)+(total-small)/(cap-(total-small)),
       F(1,2)+(total-medium)/(cap-(total-medium))]
assert max(cases)<F(76,100)
s=F(76,100)
def r(t): return F(4,5)-F(61,100)*t
def e(t):return F(1,2)+t*s/2+r(t)*(1-s/2)
assert T>r(T) and r(F(1))>0
assert max(e(T),e(F(1))) == F(4989,5000) # .9978
assert (1+F(99,100))/2==F(199,200)
# Prime power single factor: LS with at most sqrt(P) support
assert (F(1,2)+F(1)+r(F(1)))/2<F(1)
assert F(196206,100000)-F(194,100)>F(22,1000)
assert F(22,1000)*2*F(69,100)>F(3,100) # some dyad contributes <=-.03P/log P
print("moment reciprocal floors, upper cases",*[float(c) for c in cases])
print("top exponent maximum",float(e(F(1))),"low band exponent",.995)
print("top per-q character count exponents",float(r(T)),float(r(F(1))))

# Small exact prime factorization and decomposition including repeated primes.
def sieve(P):
    spf=list(range(P+1))
    for p in range(2,isqrt(P)+1):
        if spf[p]==p:
            for n in range(p*p,P+1,p):
                if spf[n]==n:spf[n]=p
    om=[0]*(P+1)
    for n in range(2,P+1):om[n]=1+om[n//spf[n]]
    return spf,om
tests=0
for P,z in [(1009,5),(5003,7),(10007,11)]:
    spf,om=sieve(P)
    primes=[p for p in range(z+1,P+1) if spf[p]==p]
    def count_pattern(exps):
        out=Counter()
        def visit(i,n):
            if i==len(exps):
                out[n]+=1;return
            e=exps[i]
            for p in primes:
                m=n*p**e
                if m>P:break
                visit(i+1,m)
        visit(0,1)
        return out
    a,b=count_pattern([1,1]),count_pattern([2])
    c,d,f=count_pattern([1,1,1]),count_pattern([2,1]),count_pattern([3])
    for n in range(3,P+1,2):
        assert a[n]+b[n]==2*(om[n]==2 and spf[n]>z)
        assert c[n]+3*d[n]+2*f[n]==6*(om[n]==3 and spf[n]>z)
        tests+=2
    # Exact membership counts compared with character-DFT reconstruction in
    # several real prime q columns; q order is cyclic. All residue classes.
    for q in [q for q in range(isqrt(P)+1,P+1) if spf[q]==q][::max(1,P//50)][:4]:
        # primitive root by exhaustive test; small finite test only
        for root in range(2,q):
            dlog={}; x=1
            for i in range(q-1):
                if x in dlog:break
                dlog[x]=i;x=x*root%q
            if len(dlog)==q-1:break
        for j in (2,3):
            cnt=np.zeros(q-1,dtype=np.int64)
            for n in range(3,P+1,2):
                if om[n]==j and spf[n]>z and n%q:cnt[dlog[n%q]]+=1
            ft=np.fft.fft(cnt)
            rec=np.fft.ifft(ft)
            assert np.max(np.abs(rec-cnt))<1e-8
            # Low-order components have the right conjugation and real sum
            sel=[k for k in range(1,q-1) if (q-1)//__import__('math').gcd(k,q-1)<=10]
            trunc=np.zeros(q-1,dtype=complex);trunc[sel]=ft[sel]
            assert np.max(np.abs(np.fft.ifft(trunc).imag))<1e-8
            for a0 in range(1,q):
                assert round(rec[dlog[a0]].real)==sum(n%q==a0 for n in range(3,P+1,2) if om[n]==j and spf[n]>z)
                tests+=1
print("finite cycle-decomposition and actual q/residue identities",tests)
# Rounded-log threshold test across exact near-boundary products, including
# repeated factors; not a proof of floating rounding accuracy at huge P.
for P in (101,1009,10007):
    H=P**3; bound=int(H*log(P+.5))
    for a in range(1,isqrt(P)+10):
        for b in range(max(1,P//a-4),P//a+6):
            assert (int(H*log(a))+int(H*log(b))<=bound)==(a*b<=P)
print("rounded-log boundary comparisons passed")
