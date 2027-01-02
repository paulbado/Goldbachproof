"""Exact parameter checks + finite diagnostics for diffuse surgery (not an arithmetic counterexample)."""
from fractions import Fraction as F
from collections import Counter
from math import ceil, floor, log, isqrt
import random


def exact():
    a,b,lo,hi=map(F,('.501','.669','1.340','1.405'))
    A,B=b-a,hi-lo
    umax=hi-a
    assert A==F('.168') and B==F('.065')
    assert lo-b>b and umax<F('.93')
    assert lo>F('1.29') and hi<F(5,3)-F('.2')
    assert F(5,3)-hi==F(157,600)
    rho=F('.260')/50-F(51,4*50**2)-F('.00002')
    assert rho==F('.00008') and rho>F('.00006')
    pair=b*umax/(A*B)
    marginal=1/A+1/a
    assert pair<F('55.4') and 1+pair<57
    assert marginal<F('7.96')<8<F(216,25)
    assert F('.94')*lo==F('1.2596')>F(5,3)-F('.5')
    quad=(F('1.88')-F('.49'))**2/F('.49')
    assert quad>F('3.9')
    print("cell area",A*B,float(A*B),"cofactor exponent",float(F(5,3)-hi),
          "Burgess exponent",float(rho))
    print("inserted ratio",float(pair),"selected cap",float(1+pair),
          "marginal",float(marginal),"quadratic lower",float(quad))
    # Check actual lattice cell counts with spacing Delta=1/n and exact
    # lower edges .5+i/n. Use integer endpoint arithmetic; no float rounding.
    for n in [100,1000,10000,100000,1000000]:
        d=F(1,n)
        imin=ceil((a-F('.5'))*n)
        imax=floor((b-F('.5'))*n)
        kmin=ceil((lo-1)*n)
        kmax=floor((hi-1)*n)
        ni=imax-imin+1
        nk=kmax-kmin+1
        z=ni*nk
        jmin,jmax=kmin-imax,kmax-imin
        assert jmin>imax
        # A diagonal intersection of the integer rectangle has at most nk points
        # (for both coordinate marginals), and exactly nk in every lower row.
        max_deg=min(ni,nk)
        assert max_deg==nk
        assert z>0
        max_prob=F(nk,z)
        coeff=F(n*n,z)*b*umax
        print("grid",n,"cells",z,"area",float(z*d*d),
              "max marginal/Delta",float(max_prob/d),"ratio bound",float(coeff))
        if n>=10000:
            assert coeff<F('55.5')
            assert max_prob/d+1/a<8


def primes_to(P):
    sieve=bytearray(b'\x01')*(P+1)
    sieve[:2]=b'\x00\x00'
    for q in range(2,isqrt(P)+1):
        if sieve[q]:
            sieve[q*q::q]=b'\x00'*((P-q*q)//q+1)
    return [n for n in range(3,P+1,2) if sieve[n]]


def diagnostic(P=100003):
    """Actual prime label windows; synthetic cell choices, no donor search.
    Finite sample illustrates prime-overlap dilution only, not asymptotic
    concentration for tiny dyadic cell mass or actual divisibility.
    """
    rng=random.Random(29122026)
    I=primes_to(P)
    Iset=set(I)
    m=len(I)
    # Use 40 artificial cells, independent of the dyad lattice (at this P
    # the real lattice is extremely coarse).
    targets=[l for l in I if rng.random()<.945]
    assigned={l:rng.randrange(40) for l in targets}
    at0=Counter(assigned.values())
    hs=list(range(2,201,2))+[2*rng.randint(1,P//2) for _ in range(400)]
    max_overlap=max_cell=0
    for h in hs:
        true=sum(l+h in Iset for l in I)
        counts=Counter(assigned[l] for l in targets if l+h in Iset)
        assert sum(counts.values())<=true
        assert all(counts[c]<=at0[c] for c in counts)
        max_overlap=max(max_overlap,true)
        max_cell=max(max_cell,max(counts.values(),default=0))
    assert max_overlap<m
    assert max_cell<max(at0.values())
    print("prime diagnostic",P,"labels",m,"targets",len(targets),
          "shifts",len(hs),"max overlap",max_overlap,
          "largest zero/nonzero cell",max(at0.values()),max_cell)


if __name__=="__main__":
    exact()
    diagnostic()
