"""Finite checks of prior-rank residue conditioning and modular bilinear switch.
Only standard library. No API. The theorem is asymptotic; finite data are diagnostics.
"""
from math import isqrt, log, ceil, exp, sqrt, pi
from cmath import exp as cexp
from itertools import combinations
from random import Random
from fractions import Fraction as Q

def spf_table(n):
    spf=list(range(n+1))
    for d in range(2,isqrt(n)+1):
        if spf[d]==d:
            for k in range(d*d,n+1,d):
                if spf[k]==k: spf[k]=d
    return spf

def fft_direct(arr, p, k):
    return sum(a*cexp(2j*pi*k*x/p) for x,a in enumerate(arr) if a)

def verify_conditional(P):
    X=ceil(P**(5/3))
    while (X-1)**3>=P**5:X-=1
    while X**3<P**5:X+=1
    H=ceil(X*exp(-sqrt(log(P))))
    spf=spf_table(X+H)
    ps=[q for q in range(3,P+1,2) if spf[q]==q]
    assert ps[-1]==P
    p=ps[-2];J=ps[:-1]
    # all source labels, and a deterministic uneven subset of prior residues.
    B=J
    A=J[::2]
    R={j%p for j in A}
    qset={q for q in J if q*q>P and q<p}
    weights={q:min(log(q)/log(P),.93) for q in qset}
    def score(n):
        if n<=1:return 0.,0
        fs=[]
        m=n
        while m>1:
            q=spf[m]
            if q in qset:fs.append(q)
            while m%q==0:m//=q
        return sum(weights[q]+weights[r]-.93 for q,r in combinations(fs,2)),len(fs)*(len(fs)-1)//2
    # actual conditional mean; includes on-the-nose n=N-l.
    vals={n:score(n) for n in range(X-p+1,X+H+1)}
    Ns=range(X+2-X%2,X+H+1,2)
    good=[N for N in Ns if N%p in R]
    direct=sum(vals[N-l][0] for N in good for l in B)
    direct_int=sum(vals[N-l][1] for N in good for l in B)
    C=[0]*p
    for j in A:
        for l in B:C[(j-l)%p]+=1
    # Exact reindexing, before dropping the two boundary strips.
    switched=sum(vals[n][1]*sum(1 for l in B if X<n+l<=X+H and (n+l)%p in R)
                 for n in range(X-p+1,X+H+1,2) if n%2==1) if (X-p+1)%2==1 else              sum(vals[n][1]*sum(1 for l in B if X<n+l<=X+H and (n+l)%p in R)
                 for n in range(X-p+2,X+H+1,2))
    assert switched==direct_int,(P,switched,direct_int)
    a=[0.]*p; aa=[0]*p
    for n in range(X+1,X+H+1):
        if n%2:
            a[n%p]+=vals[n][0];aa[n%p]+=vals[n][1]
            if n%p==0:assert vals[n][1]==0
    full=sum(c*x for c,x in zip(C,a))
    err=abs(direct-full)
    assert err<=6*(p+1)*min(len(A),len(B))+1e-8
    # Fourier identity and exact h=0 term.
    if p<=1010:
        Aarr=[int(i in R) for i in range(p)]
        Barr=[int(i in {j%p for j in B}) for i in range(p)]
        out=0j
        for k in range(p):
            out+=fft_direct(Aarr,p,-k)*fft_direct(Barr,p,k)*fft_direct(a,p,k)/p
        assert abs(out-full)<=1e-7*max(1,abs(full))
    cond=direct/(len(good)*len(B))
    uncond=sum(a)/(H/2)
    print("P,p,H,eligible,conditional,unconditioned,boundary error",P,p,H,len(good),cond,uncond,err)

def dyadic_prefix(lo,hi,N):
    """Canonical disjoint half-open dyadic subintervals inside [lo,hi)."""
    assert 0<=lo<=hi<=N
    out=[]
    def rec(a,b):
        if b<=lo or hi<=a:return
        if lo<=a and b<=hi:out.append((a,b));return
        mid=(a+b)//2
        rec(a,mid);rec(mid,b)
    if lo<hi:rec(0,N)
    return out

def check_masks():
    rng=Random(431)
    for p in (31,61,127):
        # use q and r in [1,p-1], with arbitrary signed real weights and arbitrary intervals per q
        N=1
        while N<p:N*=2
        for trial in range(20):
            qs=list(range(1,p))
            al={q:rng.choice([-1,0,1]) for q in qs}
            be={r:rng.choice([-1,0,1]) for r in qs}
            ranges={}
            blocks={}
            for q in qs:
                lo=rng.randrange(1,p);hi=rng.randrange(lo,p+1)
                ranges[q]=(lo,hi)
                intervals=dyadic_prefix(lo,hi,N)
                cover=[r for a,b in intervals for r in range(a,b)]
                assert cover==list(range(lo,hi))
                by_size={}
                for a,b in intervals:
                    by_size[b-a]=by_size.get(b-a,0)+1
                    blocks.setdefault((a,b),[]).append(q)
                assert max(by_size.values(),default=0)<=2
            k=rng.randrange(1,p)
            def e(q,r):return cexp(2j*pi*k*q*r/p)
            direct=sum(al[q]*be[r]*e(q,r) for q in qs for r in range(*ranges[q]))
            total=0j;bound=0.
            for (a,b),qq in blocks.items():
                v=sum(al[q]*be[r]*e(q,r) for q in qq for r in range(a,b))
                cap=sqrt(p*sum(al[q]**2 for q in qq)*sum(be[r]**2 for r in range(a,b)))
                assert abs(v)<=cap+1e-7
                total+=v;bound+=cap
            assert abs(total-direct)<1e-7 and abs(total)<=bound+1e-7
            assert bound<=sqrt(2*p*sum(x*x for x in al.values())*sum(x*x for x in be.values()))*(N.bit_length())+1e-7
    print("dyadic and finite-field bilinear identities: 60 arbitrary masks pass")

def constants():
    K0,K1,h=Q(5,3),Q(12,7),Q(93,100)
    J0=Q("0.092501216417") # outward rational upper bound in f4a32a0
    D0=Q(".212")
    deriv=(K1-h)/(K0-1)*(1-K0/2)
    margin=Q(".44")*D0-J0
    assert margin>Q(".00077")
    assert deriv<Q(".44")*Q(".8")
    print("J0 margin below .44 D0",float(margin),"J' upper",float(deriv))

if __name__=="__main__":
    constants()
    for P in (101,211,503,1009,2003): verify_conditional(P)
    check_masks()
