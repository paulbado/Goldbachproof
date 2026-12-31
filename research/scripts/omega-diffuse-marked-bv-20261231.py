"""Finite regressions only for diffuse marked pseudorows. No analytic theorem inferred."""
from fractions import Fraction as F
from math import log, gcd, isqrt, prod
import random

def primes(P):
    a=bytearray(b'\1')*(P+1);a[0]=a[1]=0
    for p in range(2,isqrt(P)+1):
        if a[p]:a[p*p::p]=b'\0'*((P-p*p)//p+1)
    return [p for p in range(P+1) if a[p]]

def cover(n,k):
    # Cover first k positions in power-of-two padded [0,n).
    i=0; out=[]
    while k:
        v=1<<(k.bit_length()-1);out.append(range(i,i+v));i+=v;k-=v
    return out

# Quantitative weighted integral, rational certificate from alternating log series.
x=F(41,34)-1
lo=sum((-1)**(j+1)*x**j/j for j in range(1,14))
hi=sum((-1)**(j+1)*x**j/j for j in range(1,15))
# Odd truncation upper, even truncation lower.
lo,hi=hi,lo
assert F(18,100)<lo<hi<F(19,100)
assert F(14,100)/hi>F(74,100)
assert F(14,100)/hi-F(4086,10000)>F(33,100)
print('log H bounds',float(lo),float(hi),'mark mean >',float(F(14,100)/hi))

rng=random.Random(2026123123)
for P in (5000,20000,100000,1000000):
    ps=primes(P);q0=P**.68;q1=P**.82
    qs=[q for q in ps if q0<q<=q1]
    v=int(P**(5/3)*1.01)//2
    def isprime(n):
        return n>1 and all(n%q for q in ps if q*q<=n)
    while not isprime(v):v+=1
    N=2*v
    z=3 # weak finite roughness only; asymptotic z not meaningful at small P
    W=prod(p for p in ps if p<z)
    marks={}
    for j,q in enumerate(qs):
        for ell in range(N%q,P+1,q):
            if ell>=3 and gcd(ell,W*N)==1:
                marks.setdefault(ell,[]).append(j)
    assert marks and max(map(len,marks.values()))<=2
    smooth_count=sum(all((N-ell)//qs[j]<=P for j in js) for ell,js in marks.items())
    if P >= 2**75: assert smooth_count==len(marks) # theorem x-bound for all N in full dyadic block
    # Exact two-prefix dyadic decomposition on joint counts, independently modulo d.
    tests=0
    for _ in range(50 if P>100000 else 200):
        d=rng.randint(1,25);a=rng.randrange(d)
        if gcd(a,d)!=1:continue
        bound=rng.randint(1,P);k=rng.randint(0,len(qs))
        labs=sorted(ell for ell in marks if ell%d==a)
        jmax=sum(ell<=bound for ell in labs)
        import bisect
        jmax=bisect.bisect_right(labs,bound)
        target=sum(sum(j<k for j in marks[ell]) for ell in labs[:jmax])
        got=sum(sum(j in qb for j in marks[labs[i]]) for qb in cover(len(qs),k) for lb in cover(len(labs),jmax) for i in lb)
        assert target==got;tests+=1
    m=len(ps)-1;U=sum(map(len,marks.values()));selected={}
    if len(marks)>=m:
        p=m/U
        for ell,jlist in marks.items():
            if rng.random()<min(1,p*len(jlist)):selected[ell]=rng.choice(jlist)
        # exact cardinality with admissible deletion/addition
        while len(selected)>m:del selected[next(iter(selected))]
        if len(selected)<m:
            for ell,jlist in marks.items():
                if ell not in selected:selected[ell]=jlist[0]
                if len(selected)==m:break
        assert len(selected)==m
        for ell,j in selected.items():assert (N-ell)%qs[j]==0 and gcd(ell,W*N)==1
        weight=sum(log(qs[j]) for j in selected.values())/P
        print('P,N,m,available,marks,tests,actual_mark/P,clipped',P,N,m,len(marks),U,tests,weight,U<2*m)
        # Factor the genuine reflected rows using the known anchor and a sieve SPF for cofactor.
        spf=list(range(P+1))
        for p0 in ps:
            if p0*p0>P:break
            for n0 in range(p0*p0,P+1,p0):
                if spf[n0]==n0:spf[n0]=p0
        high=low=rep=total=0.0
        for ell,j in selected.items():
            q=qs[j];v=(N-ell)//q
            assert 1<=v<=P
            fs={q:1};vv=v
            while vv>1:
                p0=spf[vv];fs[p0]=fs.get(p0,0)+1;vv//=p0
            assert prod(r**k for r,k in fs.items())==N-ell
            total+=log(N-ell)
            for r,k in fs.items():
                if r*r<=P:low+=k*log(r)
                else:high+=log(r);rep+=(k-1)*log(r)
        assert abs(high+low+rep-total)<1e-5
        print('full finite log budget/P',high/P,low/P,rep/P,total/P,'finite leading Omega target',log(N)/log(P)-.502)
    else:
        print('P,N,m,available,marks,tests: support too small',P,N,m,len(marks),U,tests)
    print('finite smooth cofactor count',smooth_count,'of',len(marks))
