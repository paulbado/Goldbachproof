"""Finite incidence checks and rational entropy certificates.
No toy parameters test the asymptotic sieve bound.
"""
from math import log, isqrt, prod, fsum
from fractions import Fraction as Q
from sympy import factorint, primerange

# log(x) for rational x>1 via the atanh series, with exact remainder.
def log_bounds(x, n=80):
    t=(x-1)/(x+1)
    s=2*sum((t**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0))
    remainder=2*t**(2*n+1)/(Q(2*n+1)*(1-t*t))
    return s,s+remainder

# Lower-tail exponent at total cutoff 0.37 ell:
lo,hi=log_bounds(Q(200,37))
assert Q(37,100)*(1+hi)<Q(995,1000)
print("low total exponent upper",float(Q(37,100)*(1+hi)))
# Upper-tail exponents at total 4.4 ell and one side 2.8 ell:
lo,hi=log_bounds(Q(11,5))
assert Q(22,5)*(1-lo)<Q(932,1000)
print("high total exponent upper",float(Q(22,5)*(1-lo)))
lo,hi=log_bounds(Q(14,5))
assert 1+Q(14,5)*(1-lo)<Q(918,1000)
print("one side high exponent upper",float(1+Q(14,5)*(1-lo)))

def I(lam,x):
    return x*(1+log(lam/x)) if x else 0.
def gamma4(counts,ell):
    return sum(I(lam,k/ell) for lam,k in zip((2/3,1/3,2/3,1/3),counts))

cases=list(map(int,primerange(5,5001)))+[11549,100003,1000003,2000003]
ps=list(map(int,primerange(2,24*(3*max(cases)+3)//100+1)))
from bisect import bisect_left,bisect_right
rows=incidences=paired=0
all_counts={}
for p in cases:
    N=3*p+3
    K=max(1,isqrt(N)//2)
    ell=log(log(N))
    # Toy cuts, identical for each label to exercise various splits.
    z0,z=7,23
    direct_total=group_total=direct_signed=group_signed=0.
    local_incidences=local_kept=0
    for i in ps[bisect_right(ps,21*N//100):bisect_left(ps,(24*N+99)//100)]:
        n=N-i
        fac=factorint(n)
        if any(e>1 for e in fac.values()):continue
        rows+=1
        small=[int(q) for q in fac if q<z]
        rough=[int(q) for q in fac if q>=z]
        a=prod(small)
        def divs(f):
            ds=[(1,1)]
            for q in f:ds += [(d*q,-s) for d,s in ds]
            return ds
        sa,ra=divs(small),divs(rough)
        ds=divs(list(map(int,fac)))
        dr={m:mu for m,mu in ds if K<m and K*m<n}
        gr={b*u:mb*mu for b,mb in sa for u,mu in ra if K<b*u and K*b*u<n}
        assert dr==gr
        t=(100*i-21*N)/(3*N)
        wt=30*t*t*(1-t)**2*log(i)
        mu_n=(-1)**len(fac)
        mark={}
        for m,mu in dr.items():
            b=prod(q for q in small if m%q==0)
            d=a//b
            assert m%b==0 and (n//m)%d==0
            cnt=(sum(q<z0 for q in small if b%q==0),sum(q>=z0 for q in small if b%q==0),
                 sum(q<z0 for q in small if d%q==0),sum(q>=z0 for q in small if d%q==0))
            assert sum(cnt)==len(small)
            score=gamma4(cnt,ell)
            assert score <= I(1,(cnt[0]+cnt[1])/ell)+I(1,(cnt[2]+cnt[3])/ell)+1e-9
            # Symmetric toy retention; many very small N have no retained rows.
            keep=(a>10 and log(2*b)*log(2*d)>2 and score>1)
            mark[m]=(keep,cnt)
            val=wt*log(n/(K*m))
            direct_total+=val
            direct_signed+=val*mu
            incidences+=1
            local_incidences+=1
            local_kept+=int(keep)
            all_counts[cnt]=all_counts.get(cnt,0)+1
        for m,mu in gr.items():
            val=wt*log(n/(K*m))
            group_total+=val
            group_signed+=val*mu
            # Reciprocal selection and parity checks.
            assert n//m in gr and gr[n//m]==mu_n*mu
            rev=mark[n//m]
            org=mark[m]
            assert rev[0]==org[0] and rev[1]==org[1][2:]+org[1][:2]
            paired+=1
    assert abs(direct_total-group_total)<1e-7
    assert abs(direct_signed-group_signed)<1e-7
    if p in (233,1049,11549,100003,1000003,2000003):
        print("toy",p,N,local_incidences,local_kept,round(direct_total,5),round(direct_signed,5))
print("labels, squarefree rows, incidences, reciprocal checks, count cells",
      len(cases),rows,incidences,paired,len(all_counts))
