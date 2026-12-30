"""Finite diagnostics for the signed primo-radius reduction.
Neither these diagnostics nor their diagnostic D choices prove the asymptotic bounds.
"""
from fractions import Fraction
from math import gcd, isqrt, prod

def table(n):
    spf=list(range(n+1))
    for q in range(2,isqrt(n)+1):
        if spf[q]==q:
            for k in range(q*q,n+1,q):
                if spf[k]==k: spf[k]=q
    return spf,[q for q in range(2,n+1) if spf[q]==q]

def factors(n,spf):
    f=[]
    while n>1:
        q=spf[n]; f.append(q); n//=q
    return f

def mu(n,spf):
    f=factors(n,spf)
    return (-1)**len(f) if len(set(f))==len(f) else 0

def phi(n,spf):
    return prod(q**(factors(n,spf).count(q)-1)*(q-1)
                for q in set(factors(n,spf)))

def h(n,N,spf):
    f=factors(n,spf)
    out=Fraction(1)
    for q in set(f):
        v=f.count(q)
        out*=Fraction(1,q**v) if N%q==0 else -Fraction(1,q**v*(q-1))
    return out

def signed_divisors(qs):
    out=[(1,1)]
    for q in qs:
        out += [(d*q,-s) for d,s in out]
    return out

def check():
    spf,ps=table(36005)
    conv_cases=0
    for N in (12,18,30,306,2310,3003,30030,36000):
        for n in range(1,257):
            lhs=Fraction(mu(n,spf),phi(n,spf)) if gcd(n,N)==1 else Fraction(0)
            rhs=sum(Fraction(mu(n//d,spf),n//d)*h(d,N,spf)
                    for d in range(1,n+1) if n%d==0)
            assert lhs==rhs,(N,n,lhs,rhs)
            conv_cases+=1

    rows=checks=heights=negative2=negative4=positive3=0
    switched_checks=0
    for p,P in zip(ps[1:],ps[2:]):
        if p>12000: break
        N=3*p+3
        z=isqrt(N)
        Ds=sorted({isqrt(P)//2, 3*isqrt(P)//4})
        Ds=[D for D in Ds if D>0 and D<z and D*D<N-P and D**3>N]
        if not Ds: continue
        I=[i for i in ps if 3<=i<=P and gcd(i,N)==1]
        rows+=len(I); heights+=1
        for D in Ds:
            lo=hi=G=0
            tails={}
            for i in I:
                a=N-i
                f=factors(a,spf)
                sd=signed_divisors(sorted({q for q in f if q<=z}))
                low=sum(s for d,s in sd if d<=D)
                high=sum(s for d,s in sd if d>D)
                assert low+high==int(len(f)==1),(p,D,i,a)
                lo+=low; hi+=high; G+=int(len(f)==1)
                checks+=1
                if len(f)==1: assert high==0
                if len(f)==2:
                    assert high==-int(f[0]>D)
                    negative2+=high<0
                if len(f)==3:
                    assert high>=0
                    if len(set(f))==3 and max(f)<=D:
                        assert high>=1
                        if all(f[j]*f[k]>D for j in range(3) for k in range(j+1,3)):
                            assert high==2
                    positive3+=high>0
                if len(f)==4 and high<0:
                    assert high==-1
                    small=sorted({q for q in f if q<=D})
                    assert len(small)==3
                    b=prod(small)
                    assert b>D and all(small[j]*small[k]<=D for j in range(3) for k in range(j+1,3))
                    r=a//b
                    assert r in f and a==b*r
                    if r>D: assert D<b<N/D and D<r<N/D
                    else: assert r in small and r*r*b*b>=a*a and r*r*D**3>=a*a
                    negative4+=1
                if p<=251:
                    for d,s in sd:
                        if d>D:
                            k=a//d
                            assert k<=N//D and N-k*d==i
                            tails[(k,d,i)]=s

            assert G==lo+hi
            if p<=251:
                Iset=set(I)
                # Independent enumeration of switched intervals
                dual={}
                for k in range(1,N//D+1):
                    for d in range(max(D+1,(N-P+k-1)//k),(N-3)//k+1):
                        i=N-k*d
                        if i not in Iset: continue
                        fd=factors(d,spf)
                        if len(fd)==len(set(fd)) and all(q<=z and N%q for q in fd):
                            dual[(k,d,i)]=(-1)**len(fd)
                assert dual==tails
                switched_checks+=1
    print('convolution coefficient identities:',conv_cases)
    print('heights:',heights,'distinct height-label pairs:',rows,'cutoff-row checks:',checks)
    print('negative semiprime rows:',negative2,'negative four-factor rows:',negative4,
          'positive three-factor rows:',positive3,'independent switch checks:',switched_checks)

    # Actual five-factor counter-obstruction at a diagnostic cutoff (not asymptotic D).
    p,P,N,i,D=354139,354143,1062420,73,500
    small_spf,small_ps=table(isqrt(N)+1)
    def prime_trial(n):
        return n>=2 and all(n%q for q in small_ps if q*q<=n)
    assert prime_trial(p) and prime_trial(P) and not any(prime_trial(t) for t in range(p+1,P))
    a=N-i; f=[11,13,17,19,23]
    assert prime_trial(i) and gcd(i,N)==1 and prod(f)==a and all(prime_trial(t) for t in f)
    assert D*D<a and D**3>N and D<isqrt(N)
    sd=signed_divisors(f)
    assert sum(s for d,s in sd if d<=D)==6
    assert sum(s for d,s in sd if d>D)==-6
    print('actual diagnostic obstruction:',p,P,N,i,D,a,'tail -6')

if __name__=='__main__':
    check()
