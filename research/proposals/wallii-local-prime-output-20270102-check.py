"""Finite exact diagnostics for restricted prime-row support and singular tail.
Not a check of Grimmelt's analytic claims or an infinite theorem.
The counterfeit scale R_test=P^.68/4 is as in the preceding finite diagnostic.
"""
from collections import defaultdict, Counter
from fractions import Fraction as F
from math import gcd
from sympy import integer_nthroot, isprime, prevprime, primerange, factorint, divisors, totient, mobius
alpha=F(263,500)
h_exp=alpha*(F(1,9)+F(1,500))
assert h_exp==F(133867,2250000)
assert h_exp*F(42,25)==F(937069,9375000)<F(1,10)<F(51,500)
assert alpha*F(5,3)==F(263,300)>F(17,25)
assert alpha*F(42,25)==F(5523,6250)<1
assert F(42,25)**2<3
assert alpha*F(19,10)==F(4997,5000)<1
assert h_exp*F(19,10)<F(114,1000)<F(115,1000)
assert F(19,10)**2<4

def floorpow(P,a,b):
    return int(integer_nthroot(P**a,b)[0])

def ceilpow(P,a,b):
    k=floorpow(P,a,b)
    return k if k**b==P**a else k+1

def phivals(T):
    phi=list(range(T+1)); mu=[1]*(T+1)
    for p in primerange(2,T+1):
        for q in range(p,T+1,p):
            phi[q]-=phi[q]//p; mu[q]*=-1
        for q in range(p*p,T+1,p*p):
            mu[q]=0
    return phi,mu

# Finite absolute tail arithmetic, checking exact d,e split and explicit
# upper bound on square Q, so Q^(-1/4) is rational; endpoint log is
# conservatively majorized by an integer bit length.
T=1024
phi,mu=phivals(T)
tail_cases=0
for left,H in [(1,10),(97,19),(1024,17),(50000,24),(1234567,33)]:
    ns=range(left,left+H+1)
    for Q,root in [(16,2),(81,3),(256,4)]:
        total=F(0)
        for n in ns:
            for q in range(Q+1,T+1):
                if mu[q]==0: continue
                d=gcd(q,n); e=q//d
                v=F(phi[d],phi[q]**2)
                assert v==F(1,phi[d]*phi[e]**2)
                assert d*d>Q or e*e>Q
                total+=v
        assert total<=330*F(H,root)+150*(1+(left+H).bit_length())
        tail_cases+=1
print('exact singular tail truncated cases',tail_cases)

stats=Counter(); minrows=None; mincase=None; sample=None
for P in [50021,100003,200003]:
    p=int(prevprime(P)); R=(floorpow(P,17,25)-1)//4
    x0,x1=ceilpow(P,5,3),floorpow(P,42,25)
    witnesses=defaultdict(set)
    for r in primerange(R+1,2*R+1):
        inv=pow(p,-1,r)
        for j in primerange(R//2+1,R+1):
            h=(3-j)*inv%r
            if h%2==0: h+=r
            N=p*h+j
            if not (x0<=N<=x1): continue
            b=(N-3)//r
            if b>=P and isprime(b): continue
            assert (N-3)%r==0 and all(q<P for q in factorint(N-3))
            assert all(q<P for q in factorint(N-j))
            witnesses[N].add((j,h,r))
    for N,ws in witnesses.items():
        j,h,r=next(iter(ws))
        # Use primitive right endpoint X=N; exact floors of Y and 2Y.
        Yfloor=floorpow(N,263,500)
        twoYfloor=int(integer_nthroot(2**500*N**263,500)[0])
        assert 2*Yfloor<=twoYfloor<=2*Yfloor+1
        assert j<Yfloor and twoYfloor<P
        certs=[i for i in primerange(Yfloor+1,twoYfloor+1)
               if isprime(N-i)]
        assert certs and all(i>j and N-i>P for i in certs)
        stats['counterfeit_heights']+=1; stats['unused_prime_rows']+=len(certs)
        minrows,mincase=(len(certs),(P,N,j,certs[0])) if minrows is None or len(certs)<minrows else (minrows,mincase)
        if sample is None: sample=(P,N,j,h,r,certs[0],N-certs[0],len(certs))
    print(P,'counterfeit heights',len(witnesses))
print(dict(stats),'minimum unused prime rows',minrows,'minimum example',mincase,'first sample',sample)
