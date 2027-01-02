"""Exact rational constants and finite transport/Mobius tests for an abstract
fractional-incidence countermodel. Not a Goldbach test or analytic proof."""
from fractions import Fraction as F
from math import isqrt
from bisect import bisect_right
from collections import defaultdict

def log_bounds(x, n=30):
    assert x >= 1
    y=(x-1)/(x+1)
    s=sum((2*y**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    return s,s+2*y**(2*n+1)/((2*n+1)*(1-y*y))

def constants():
    a,b=F(667,1000),F(99,100)
    R=lambda t:F(13,18)+F(1,100)-t/2
    ra,rb=R(a),R(b)
    i0,i1=(2*x for x in log_bounds((1-rb)/(1-ra)))
    l0,l1=log_bounds(ra/rb)
    j0,j1=4*l0+i0,4*l1+i1
    c0,c1=F(2,3)/j1,F(2,3)/j0
    ln2lo,ln2hi=log_bounds(F(2))
    # Exact upper enclosure for 1/sqrt(2).
    invroot_hi=F(707107,10**6)
    assert invroot_hi**2>F(1,2)
    cap_hi=F(1,2)-c0*i0+2*c1*ln2hi/(1-invroot_hi)
    assert F(26114,10**5)<c0<c1<F(26115,10**5)
    assert cap_hi<F(16118,10000)<F(5,3)
    assert 2*c1*ln2hi<F(363,1000)<a
    assert c1/(1-ra)<F(44,100)
    assert 1+c1/(1-ra)*(2/rb-1)<F(43,10)<2/(1-a)
    assert F(81,100)-2*ra>F(1,100)
    assert (1-ra)*F(2,5)-F(19,100)>F(1,20)
    # The remainder exponent .81 is less than the smallest diagonal .8335.
    assert F(81,100)<(1+a)/2
    invroot_lo=F(707106,10**6)
    assert invroot_lo**2<F(1,2)
    clique_lo=2*F(99,100)*c0*ln2lo/F(95,100)*sum((invroot_lo**j for j in range(16)),F(0))
    assert clique_lo>F(127,100)
    print('actual clique violation lower (sigma<=.01)',float(clique_lo))
    print('R endpoints',float(ra),float(rb))
    print('I,J bounds',float(i0),float(i1),float(j0),float(j1))
    print('c* bounds',float(c0),float(c1),'composite cap upper',float(cap_hi))
    return

def sieve(P):
    sp=[0]*(P+1)
    for p in range(2,isqrt(P)+1):
        if sp[p]:continue
        for n in range(p*p,P+1,p):
            if not sp[n]:sp[n]=p
    primes=[n for n in range(2,P+1) if not sp[n]]
    return sp,primes

def lam_mu(X,sp):
    lam=[1]*(X+1);mu=[1]*(X+1)
    for n in range(2,X+1):
        p=sp[n] or n;m=n//p
        lam[n]=-lam[m]
        mu[n]=-mu[m] if m%p else 0
    return lam,mu

def transport_test():
    # Toy parameters give enough reserve to test positivity at finite size;
    # they do not claim to be in the asymptotic scaling B(t),R(t).
    P=800_000;X=350;D=17
    sp,primes=sieve(P)
    lam,mu=lam_mu(X,sp)
    exact=0;negative=0;max_weight=F(0);bins=0
    def odd_multiples(a,b,d):
        return ((b//d+1)//2)-((a//d+1)//2)
    for lo,hi in [(180000,280000),(280000,400000),(400000,650000),(650000,800000)]:
      H=hi-lo
      # Bins start above X^2 so all prime carriers r exceed X.
      assert lo>X*X
      x=X
      for alpha in (F(1,10),F(1,5),F(1,4)):
        base=1-alpha
        masses=defaultdict(F);sizes={}
        def candidates(n):
            low=max(x,lo//n);high=hi//n
            return max(0,bisect_right(primes,high)-bisect_right(primes,low))
        for n in range(1,x+1,2):
            m=alpha*F(H,x)*(1-lam[n])
            if not m:continue
            k=1 if (n>D and not sp[n] and n>1) else n
            sizes[k]=candidates(k)
            assert sizes[k]>0
            masses[k]+=m
        targets={}
        for e in range(1,D+1,2):
            targets[e]=F(H,2*e)
        err={e:targets[e]-base*odd_multiples(lo,hi,e)-sum((v for k,v in masses.items() if k%e==0),F(0)) for e in targets}
        corrections={e:sum((mu[k]*err[e*k] for k in range(1,D//e+1,2)),F(0)) for e in targets}
        for e,debit in corrections.items():
            sizes[e]=candidates(e)
            assert sizes[e]>0
            masses[e]+=debit
            negative+=int(debit<0)
        # All actual classes are disjoint: n<=x and a unique prime r>x.
        for k,v in masses.items():
            per=base+v/sizes[k]
            assert per>=0,(k,per)
            max_weight=max(max_weight,per)
        for e in targets:
            actual=base*odd_multiples(lo,hi,e)+sum((v for k,v in masses.items() if k%e==0),F(0))
            assert actual==targets[e]
            exact+=1
        bins+=1
    print('finite profile-moment equalities',exact,'bins/mixes',bins,'negative corrections',negative,'max toy weight',float(max_weight))
if __name__=='__main__':
    constants()
    transport_test()
