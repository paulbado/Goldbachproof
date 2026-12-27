"""Finite checks of the rank-chain necessary filter, not Goldbach verification."""
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt

def primes(n):
    return [x for x in range(2,n+1) if all(x%d for d in range(2,isqrt(x)+1))]

def law(a):
    ks = tuple(range(a+2,a*a+1,2))
    ps = [s for s in primes(a*a) if s>2 and a%s]
    masks = [sum(1<<i for i,k in enumerate(ks) if k%s==0) for s in ps]
    suffix=[0]*(len(ps)+1)
    for i in range(len(ps)-1,-1,-1):
        suffix[i]=suffix[i+1]|masks[i]
    @lru_cache(None)
    def go(i,blocked):
        t=next(t for t,k in enumerate(ks) if not (blocked>>t)&1)
        if not (suffix[i]>>t)&1:
            return F(a,ks[t]-1)
        if not masks[i]&~blocked:
            return go(i+1,blocked)
        v=F(1,ps[i]-1)
        return (1-v)*go(i+1,blocked)+v*go(i+1,blocked|masks[i])
    return go(0,0)

def check():
    pp=primes(1000)
    prime_set=set(primes(10000))
    count=actual_count=coarse_misses=false_positives=0
    for ip,p in enumerate(pp):
        for a in (3,5,7,9):
            for ij in range(2,ip+1):
                j=pp[ij]; q=pp[ij-1]; N=a*p+j
                bound=(N-3)//q
                eligible=[]
                for k in range(a+2,bound+1,2):
                    g=gcd(k,N)
                    if g==1 or (g in prime_set and g<=q and (N-g)%k==0
                                and q<=(N-g)//k<=p and (N-g)//k in prime_set):
                        eligible.append(k)
                # Independent owner search directly by r and ell, not the quotient rule.
                actual=any(3 <= (N%r or r) <= q and (N%r or r) in prime_set
                           for r in pp[ij-1:ip+1])
                assert not actual or eligible,(p,a,j,N,q)
                k0=next(k for k in range(a+2,N+2,2) if gcd(k,N)==1)
                count+=1
                actual_count+=actual
                coarse_misses+=actual and k0>bound
                false_positives+=bool(eligible) and not actual
    print("tests, actual owners, naive-coprime misses, filter false positives:",
          count,actual_count,coarse_misses,false_positives)
    c=law(3)
    assert c==F(131,192)
    for a in (3,5,7,9):
        c=law(a)
        assert 0<c<F(a,a+1)
        print(a, "survivor upper fraction", c, float(c), "excluded lower fraction",float(1-c))
    # Explicit exceptional examples in both directions.
    assert 98==7*13+7 and gcd(98,7)==7
    assert all((40-3)%r!=0 for r in (3,5))
    assert (2240//5-1)%3==0 and (2240//7-1)%11==0
    assert (280//7-1)%3==0 and (280//5-1)%11==0

if __name__=="__main__":
    check()
