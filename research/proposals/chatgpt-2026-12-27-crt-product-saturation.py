"""Finite diagnostic checks for product-saturation switching; not a proof."""
from fractions import Fraction
from itertools import product
from math import gcd, prod
from random import Random

def primes(n):
    a = bytearray(b'\x01')*(n+1)
    a[:2] = b'\0\0'
    for p in range(2,int(n**.5)+1):
        if a[p]:
            a[p*p:n+1:p] = b'\0'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if a[p]]

def check_roots():
    cases3=cases4=0
    for p in (5,7,11,13):
        for r in range(1,p):
            for n in range(p):
                # count via exact residue sets; not the advertised product formula
                for b in range(p):
                    if n==b==0:
                        continue
                    count=sum(1 for q,a,c in product(range(p),repeat=3)
                              if q and (n-b*r*q)%p and
                              (n-b*r*q-2*a*q)%p and (n-b*r*q-2*c*r)%p)
                    s=1 if n*b%p==0 else 2
                    assert count==(p-s)*(p-1)**2, (p,n,b,r,count)
                    cases3+=1
                # verify 4-coordinate good tuple number even if p divides both N,b
                count=sum(1 for b,q,a,c in product(range(p),repeat=4)
                          if q and (n-b*r*q)%p and
                          (n-b*r*q-2*a*q)%p and (n-b*r*q-2*c*r)%p)
                assert count==(p-1)**4
                cases4+=1
    for p in primes(10000):
        if p<5: continue
        x=Fraction(1,p)
        delta=x/((1-x)**3*(1-2*x))
        assert delta<=x+25*x*x
        assert (1+delta)*(1-x)<=1+25*x*x
        assert (1+Fraction(p,(p-1)**2))*(1-x)==1+Fraction(1,p*(p-1))
    print('local cases (fixed b, variable b):',cases3,cases4)

def check_switch():
    rng=Random(20261227)
    cases=tuples=sat=0
    for P in (101,503,1009,2003,5003):
        I=primes(P)[1:]
        J=[q for q in I if q*q>P]
        # factor rows via exact residue progression, independent of switching
        for _ in range(32):
            low=int(P**(5/3))+1
            high=int(P**(12/7))
            N=2*rng.randrange((low+1)//2,high//2+1)
            fibers={q:[i for i in I if (N-i)%q==0] for q in J}
            rows={i:[] for i in I}
            for q,fs in fibers.items():
                for i in fs: rows[i].append(q)
            direct=switched=ds=ss=0
            for i,fs in rows.items():
                for ix,q in enumerate(fs):
                    for r in fs[:ix]:
                        weight=q*r
                        d=(len(fibers[q])-1)*(len(fibers[r])-1)
                        direct+=weight*d
                        # fixed rational cutoff qr>=N/P^.05
                        is_sat=(q*r)**20*P>=N**20
                        if is_sat: ds+=weight*d
                        b=(N-i)//(q*r)
                        assert b*q*r==N-i and b%2
                        if N%i: assert gcd(b,N)==1
                        seen=set()
                        for j in fibers[q]:
                            if j==i: continue
                            for k in fibers[r]:
                                if k==i: continue
                                a=(i-j)//(2*q); c=(i-k)//(2*r)
                                assert a and c
                                assert (N-b*r*q, N-b*r*q-2*a*q,
                                        N-b*r*q-2*c*r)==(i,j,k)
                                assert abs(a)*2*q<=P and abs(c)*2*r<=P
                                assert (b,a,c) not in seen
                                seen.add((b,a,c))
                        switched+=weight*len(seen)
                        tuples+=len(seen)
                        if is_sat:
                            ss+=weight*len(seen)
                            sat+=len(seen)
            assert (direct,ds)==(switched,ss)
            cases+=1
    print('heights:',cases,'three-label tuples:',tuples,'saturated tuples:',sat)

if __name__=='__main__':
    check_roots()
    check_switch()
