from fractions import Fraction as F
from collections import defaultdict
from random import Random
from math import isqrt

def J(u,j): return sum((u**k/k for k in range(1,j+1)),F(0))+u**(j+1)/((j+1)*(1-u))
c=F(51,50); h=F(2,3); b=F(1,500); g=F(1,2000000); K=F(42,25)
A=F(197,300)+c/6-2*J(F(1,3),16)
B=2*K*J(2*b,4); C=K*g/b
assert A>F('0.0157364504') and B<F('0.013466951896')
assert C==F('.00042') and A-B-C>F('.0018')
assert F('.0018')/4>F('.00044')
assert 2*F('.0018')>F('.0035')
print(float(A),float(B),float(C),float(A-B-C))
def primes(P): return [i for i in range(2,P+1) if all(i%d for d in range(2,isqrt(i)+1))]
def factor(n):
    a=[]; d=2
    while d*d<=n:
        while n%d==0:a.append(d);n//=d
        d+=1
    if n>1:a.append(n)
    return a

# Relaxed finite cutoff d>2 and q>sqrt(P); test exact transfer only,
# not asymptotic numerical existence or BadFamily hypothesis.
rng=Random(130213); total=0; systems=0
for P in [101,251,503,1009,2003]:
    I=primes(P)[1:]; m=len(I)
    for j in range(20):
        N=2*rng.randrange(P*3,P*30)
        rows={i:factor(N-i) for i in I}
        owners=defaultdict(set)
        for i,fs in rows.items():
            for q in set(fs):
                if q*q>P and q<=P: owners[q].add(i)
        M=defaultdict(list)
        for i,fs in rows.items():
            low=sorted([r for r in fs if r*r<=P],reverse=True)
            d=1
            for r in low:
                d*=r
                if d>2:break
            if d<=2:continue
            for q in set(r for r in fs if r*r>P and r<=P):
                if q*len(owners[q])<=c*m:continue
                D=q*d
                assert (N-i)%D==0 and max(factor(D))==q
                M[D].append(i)
        for D,ls in M.items():
            ls.sort(); assert len(ls)==len(set(ls))
            assert all((j-i)%(2*D)==0 for i,j in zip(ls,ls[1:]))
            assert len(ls)<=1+(P-3)//(2*D)
            total+=len(ls)
        if M:
            assert sum(map(len,M.values()))<=len(M)*(1+(P-3)//(2*min(M)))
        systems+=1
print('PASS',systems,'actual-label finite systems,',total,'marked modulus incidences')
