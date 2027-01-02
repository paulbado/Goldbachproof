"""Rational certificates and finite transfer diagnostics for terminal-density correction.
No finite-to-infinite implication: analytic dependencies remain separate paper inputs.
"""
from fractions import Fraction as F
from math import ceil, factorial, isqrt, log
from random import Random
from sympy import primerange, factorint

D=F(3,200); J=128; c=F(500,29)
T=D*D/(2*(1-D))*F(J+1,J)
B0=F(1,2)+c*T
A=lambda K:1-B0/(K-1+D)
K0=F(5,3); K1=F(42,25)
assert A(K0)==F(39418513,149543488)
ell=F(6932,10000)
assert sum(ell**k/factorial(k) for k in range(11))>2
assert 4*A(K0)**3/ell**2>F(1524,10000)
print("density lower", A(K0), float(A(K0)), float(A(K1)))
print("weighted lower", float(4*A(K0)**3/ell**2))

def log_upper(r):
    z=(r-1)/(r+1)
    assert 0<z<1
    return 2*sum(z**(2*k+1)/F(2*k+1) for k in range(16))+2*z**33/(33*(1-z*z))

def quad(beta,K,n=128):
    step=beta/n
    S=F(0)
    a=F(1,2)
    for j in range(n):
        c=1-(j+1)*step
        b=(K-j*step)/2
        assert a<b<c
        ratio=b*(c-a)/(a*(c-b))
        G=log_upper(ratio)/c**2+(1/(c-b)-1/(1*c-a))/c
        S+=F(ceil(G*10**12),10**12)
    return S*step*8

for beta,h,coefficient,expected in [
    (F(23,4000),F(25,10000),F(1,10**7),
        [F(4175976075660467,16000000000000000), F(17601222287876753,64000000000000000)]),
    (F(29,5000),F(27,100000),F(1,10**10),
        [F(2632944017446571,10000000000000000),F(22195150612037489,80000000000000000)]),
]:
    for K,b in zip([K0,K1],expected):
        assert quad(beta,K)==b and A(K)-b>h
        print("localized", beta,K,"upper",b,"margin",float(A(K)-b))
    assert 4*h**3/ell**2>coefficient

# exact nonsmooth-owner integral polynomial bound
Jns=sum(v*F(1,6)**(j+1)/(j+1) for j,v in [(1,F(3,2)),(2,F(9,4)),(3,F(-1)),(4,F(1))])
assert Jns==F(1877,77760)<F(1,36)
a=F(98,100); eps=F(1,100); doubles=F(2008376358,10**10)
W=a*a*doubles-a*(1+eps)*Jns
assert W>F(16899,100000)
assert (F(168,1000)-F(16,100))/(F(103,100)-F(16,100))>F(9,1000)
print("average loss bound", Jns, float(Jns), "weighted mean lower",float(W))
# Verify exact-double lower from pinned prior certificate
assert F(32535697001287,162000000000000)>doubles

rng=Random(1202)
# Check exact layer-cake for every grid threshold, its neighbors, and rational samples.
args=[F(0),F(1)]+[1-D*j/J+t for j in range(J+1) for t in [-F(1,10**8),F(0),F(1,10**8)]]
args.extend(F(rng.randrange(0,100001),100000) for _ in range(3000))
for ai in args:
    if 0<=ai<=1:
        assert min(D,1-ai) >= D-(D/J)*sum(ai>1-D*j/J for j in range(1,J+1))
print("finite layer cake tests",len(args))

# Check transfer inequality with actual rational owner counts
heights=centers=incidences=0
for P in [101,251,503,1009,2003]:
    I=list(map(int,primerange(3,P+1))); m=len(I)
    low=ceil(P**(5/3)); high=int(P**(42/25))
    while low**3<P**5: low+=1
    while (low-1)**3>=P**5: low-=1
    while high**25>P**42: high-=1
    while (high+1)**25<=P**42: high+=1
    for N in [2*rng.randint((low+1)//2,high//2) for _ in range(40)]:
        heights+=1
        # Positive test scale, NOT asymptotic U=P/L^5 which is not meaningful here.
        U=P-1
        powers={}
        primes={}
        S=[]
        for i in I:
            pfs={int(q):int(e) for q,e in factorint(N-i).items()}
            powers[i]=[q**j for q,e in pfs.items() for j in range(1,e+1)]
            primes[i]=[q for q in pfs if 2*q*q>P and q<=U]
            if all(t<=U for t in powers[i]):
                S.append(i)
        core=set(S)
        # Finite peeling, threshold R=1 only.
        while True:
            owners={}
            for i in core:
                for t in powers[i]:
                    owners.setdefault(t,[]).append(i)
            bad=next((ss for ss in owners.values() if len(ss)<=1),None)
            if bad is None: break
            core.difference_update(bad)
        countsI={};countsC={}
        for i in I:
            for q in primes[i]:
                countsI[q]=countsI.get(q,0)+1
                if i in core:
                    countsC[q]=countsC.get(q,0)+1
        # finite algebra checks for actual n_q,m,q, using a no stronger than their realized full slack
        pairrows=[(i,*sorted(primes[i])[:2]) for i in core if len(primes[i])>=2]
        if pairrows:
            # a0 = min over selected q of q(n_q^I−1)/m, >0 due peeling
            qs={q for i,q,r in pairrows for q in [q,r]}
            a0=min(F(q*(countsI[q]-1),m) for q in qs)
            up=max(F(q*countsI[q],m) for q in qs)
            Wsum=F(0); cost=F(0); Dsum=F(0)
            for i,q,r in pairrows:
                vq=F(q*(countsC[q]-1),m); vr=F(r*(countsC[r]-1),m)
                dq=F(q*(countsI[q]-countsC[q]),m); dr=F(r*(countsI[r]-countsC[r]),m)
                assert vq>=max(F(0),a0-dq) and vr>=max(F(0),a0-dr)
                assert vq*vr>=a0*a0-a0*(dq+dr)
                Wsum+=vq*vr;cost+=dq+dr
                # actual internally distinct other owners
                oq={j for j in core-{i} if q in primes[j]}
                orr={j for j in core-{i} if r in primes[j]}
                assert not oq&orr
                incidences+=len(oq)+len(orr)
            Dsum=sum(countsI[q]-countsC[q] for q in qs)
            assert cost<=up*Dsum
            assert Wsum>=a0*a0*len(pairrows)-a0*up*Dsum
            centers+=len(pairrows)
print("genuine finite core transfer",heights,"heights", centers,"centers",incidences,"incidences")
