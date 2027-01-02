from math import isqrt
from itertools import pairwise
from fractions import Fraction

P=1_000_003
# Exact power comparisons (avoid relying on floating points in verification).
def in_pow(x, p, lo, hi):
    return x**lo.denominator > p**lo.numerator and x**hi.denominator <= p**hi.numerator
def prime_sieve(n):
    pr=bytearray(b'\x01')*(n+1)
    pr[:2]=b'\x00\x00'
    for i in range(2,isqrt(n)+1):
        if pr[i]: pr[i*i::i]=b'\x00'*((n-i*i)//i+1)
    return pr
pr=prime_sieve(P)
assert pr[P]
qs=[q for q in range(int(P**.52),int(P**.54)+2) if pr[q] and in_pow(q,P,Fraction(13,25),Fraction(27,50))]
rs=[r for r in range(int(P**.85),int(P**.87)+2) if pr[r] and in_pow(r,P,Fraction(17,20),Fraction(87,100))]
lo,hi=1,P**2
while lo<hi:
    mid=(lo+hi)//2
    if mid**3>=P**5: hi=mid
    else: lo=mid+1
X=lo
# Use candidate i semiprime with both prime factors > P^.25.
cut=1
while (cut+1)**4<=P: cut+=1
pl=[p for p in range(cut+1,P+1) if pr[p]]
sem=bytearray(P+1); fac={}
for p in pl:
    if p*p>P: break
    for ell in pl:
        if ell<p: continue
        if p*ell>P: break
        sem[p*ell]=1
        fac[p*ell]=(p,ell)
# Pick twin column primes near geometric center, rows q*v near target band.
found=False
for r1,r2 in pairwise(rs):
    if r2-r1!=2: continue
    A=(X+r1-1)//r1
    B=(3*X)//(2*r2)
    row=sorted((q*v,q,v)
         for q in qs
         for v in range((A+q-1)//q,(B//q)+1)
         if v%2 and v*v<P)
    for (a1,q1,v1),(a2,q2,v2) in pairwise(row):
        if q1==q2 or a2-a1>6: continue
        prod=[a1*r1,a1*r2,a2*r1,a2*r2]
        if len(set(prod))!=4 or max(prod)-min(prod)>=P-3:continue
        for N in range(max(prod)+3,min(min(prod)+P, max(prod)+150_003)+1,2):
            assert N%2==0
            ii=[N-t for t in prod]
            if all(sem[i] for i in ii):
                assert P**5<=N**3 and N**25<=P**42
                for a,q,v in ((a1,q1,v1),(a2,q2,v2)):
                    assert a==q*v and v*v<P
                    for r in (r1,r2):
                        assert P**1295<=(q*r)**1000<=P**1414
                        assert P<q*r and q<r<P
                assert all(p>cut and ell>cut for i in ii for p,ell in (fac[i],))
                print('P,N,rough_cut',P,N,cut)
                print('rows (a,q,v)',(a1,q1,v1),(a2,q2,v2),'cols',r1,r2)
                print('actual composite positions and prime factors',[(i,fac[i]) for i in ii])
                found=True
                break
        if found:break
    if found:break
assert found
# Exact finite sanity of injection over pairs (q,r,v) in a short product band.
prods={}
for q in qs:
    for r in rs:
        lo=(X+q*r-1)//(q*r)
        hi=(3*X)//(2*q*r)
        for v in range(lo|1,hi+1,2):
            assert v*v<P
            n=q*r*v
            assert n not in prods
            prods[n]=(q,r,v)
print('unique product count',len(prods),'q-count',len(qs),'r-count',len(rs),'semiprime candidates',sum(sem))
