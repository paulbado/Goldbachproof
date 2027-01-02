"""Exact constant and finite arithmetic checks for rough-divisor normalized common-owner peel.
No claim of asymptotic BV tests or BadFamily existence. Python standard library only."""
from fractions import Fraction as F
from math import isqrt
from collections import defaultdict

def J(u,k):
    return sum(u**j/F(j) for j in range(1,k+1)) + u**(k+1)/((k+1)*(1-u))

c=F(51,50); K=F(42,25); h=F(2,3)
b0=F(21,10000); sigma=F(1,20000); b=b0-sigma
gamma=F(1,100000000); kappa=F(2,10**13)
loss=kappa/(2*gamma)
margin=F(197,300)+c/6-2*J(F(1,3),16)-2*K*J(2*b0,6)-K*gamma/sigma-K*loss
assert b==F(41,20000)
assert loss==F(1,100000)
assert margin>F(12,10000)
assert F(12,10000)/4>F(29,100000)
assert 2*F(12,10000)>F(23,10000)
print("rational margin:",float(margin), "core loss:",float(loss), "d exponent:",float(b))

def isprime(x):
    return x>=2 and all(x%d for d in range(2,isqrt(x)+1))
def factors(n):
    fs=[]
    k=2
    while k*k<=n:
        while n%k==0:
            fs.append(k);n//=k
        k+=1
    if n>1:fs.append(n)
    return fs
def product(xs):
    v=1
    for x in xs:v*=x
    return v
def divisors(fs):
    ds={1}
    for p in fs:ds|={d*p for d in ds}
    return ds

# Relaxed powers and a much larger normalized threshold for finite examples so
# there are nontrivial deletions. Simultaneous peeling including low composites.
tested=marks=removed=0
for P in (101,251,503,1009,2003):
    I=[i for i in range(3,P+1,2) if isprime(i)]
    m=len(I); rt=isqrt(P)
    for j in range(15):
        N=2*(P*rt//2+j*31+1)
        fac={i:factors(N-i) for i in I}
        divs={i:divisors(fac[i]) for i in I}
        # finite relaxed analogues: low factors >=3, low divisor d<=2*sqrt P;
        # q>sqrt P, q <= P; choose low d>2 by descending prime-factor product.
        rough={d for i in I for d in divs[i]
               if 1<d<=3*rt and all(3<=p<=rt for p in factors(d))}
        powers={p**e for i in I for p in set(fac[i])
                for e in range(1,fac[i].count(p)+1) if p**e<=P}
        rules=[(d,m//(5*d)) for d in rough]+[(d,1) for d in powers]
        C=set(I)
        deletions=defaultdict(int)
        again=True
        while again:
            again=False
            for d,t in rules:
                own={i for i in C if d in divs[i]}
                if 0<len(own)<=t:
                    C-=own;deletions[(d,t)]+=len(own);again=True
        assert all(0==sum(d in divs[i] for i in C) or sum(d in divs[i] for i in C)>t for d,t in rules)
        assert len(I)-len(C)<=sum(t for d,t in rules)
        assert all(lost<=t for (d,t),lost in deletions.items())
        removed+=len(I)-len(C)
        counts=defaultdict(int)
        for i in C:
            lows=[p for p in fac[i] if 3<=p<=rt]
            v=product(lows)
            if v<=2:continue
            d=1
            for p in sorted(lows,reverse=True):
                d*=p
                if d>2:break
            assert d in rough and d in divs[i]
            own_d={a for a in C if d in divs[a]}
            assert len(own_d)>F(m,5*d)
            for q in sorted(set(fac[i])):
                if not rt<q<=P:continue
                own_q={a for a in C if q in divs[a]}
                if F(q*len(own_q),m)<=c:continue
                D=q*d
                assert D in divs[i] and max(factors(D))==q
                same=own_d & own_q
                assert same=={a for a in C if D in divs[a]}
                assert len(same)<=1+(P-3)//(2*D)
                assert all((a-a2)%(2*D)==0 for a in same for a2 in same)
                assert own_d-own_q=={a for a in C if d in divs[a] and q not in divs[a]}
                assert own_q-own_d=={a for a in C if q in divs[a] and d not in divs[a]}
                counts[D]+=1; marks+=1
        assert all(n<=1+(P-3)//(2*D) for D,n in counts.items())
        tested+=1
print("actual prime-label tests:",tested,"marked incidences:",marks,"total labels peeled:",removed)
