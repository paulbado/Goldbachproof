"""Exact rational exponent / closing-bridge certificates, finite phase/count checks."""
from fractions import Fraction as F
from math import gcd, ceil, sqrt, log, isqrt, pi
from cmath import exp
from random import Random
from pathlib import Path
import numpy as np

K0=F(5,3)
ETA=F(1,1000)

def mixed_margin(s, k, lam, u=F(1,2)):
    # each term after summing d and frequencies
    assert K0-s-lam>0 and 0<lam<F(1,2)
    return min(1-s-lam+u/2,
               (3-k-s-3*lam-ETA)/2,
               1-s+(K0-1-lam)/2)

def old_margin(s,k,lam):
    assert K0-s-lam>2*(s-1)+2*lam
    assert F(3,2)-(k-1+ETA)-lam>0
    return min(1-s-lam+(F(1,2)-lam)/2,
               1-F(7,8)*s-lam,
               1-s-lam+(K0-s-lam)/2,
               (7-k-F(9,2)*s-7*lam-ETA)/6)

def certificates():
    for s,k,lam,u in [('1.10','1.68','.071','.5'),
                       ('1.10','1.75','.048','.5'),
                       ('1.20','1.68','.038','.5'),
                       ('1.22','1.68','.025','.5'),
                       ('1.17','1.75','.025','.5'),
                       ('1.29','1.68','.008','.64')]:
        s,k,lam,u=map(F,(s,k,lam,u))
        margin=mixed_margin(s,k,lam,u)
        assert margin>=F(15,10000)
        print('mixed',str(s),str(k),str(lam),str(u),'margin',str(margin),'cap',float(2/lam))
    a=F(1);debit=F()
    for b,lam in [('1.02','.10'),('1.04','.092'),('1.06','.085'),('1.08','.078'),('1.10','.071')]:
        b,lam=F(b),F(lam)
        margin=old_margin(b,F('1.68'),lam) if a==1 else mixed_margin(b,F('1.68'),lam)
        assert margin>=F(15,10000)
        # unordered reciprocal mass <= (b-1)^2-(a-1)^2
        debit+=F(1,4)*(2/lam-1)*((b-1)**2-(a-1)**2)
        print('debit cell',float(a),float(b),'lambda',float(lam),'margin',str(margin),'cum debit',float(debit))
        a=b
    assert debit<F('.061088')
    for B,D,I,c in [(0,'.12078','.04742','.14'),(16,'.11428','.05364','.10'),(32,'.11759','.05042','.12')]:
        D,I,c=map(F,(D,I,c))
        # gap > .0013, by exact rational squaring (positive first factor)
        assert D-debit>F('.0013')
        assert (D-debit-F('.0013'))**2>c*I/2
        assert c*I/2>F('.05')**2
        assert F('.699')-c*F('.25')/(4*F('.05'))>0
        print('B',B,'remaining cap',float(c),'gap',float(D-debit)-sqrt(float(c*I/2)))
    print('exact total debit',debit,float(debit))

def phase_checks():
    rng=Random(29401); nn=0
    for _ in range(4000):
        d=rng.randint(1,80); k=rng.randint(1,120);N=rng.randint(10**4,10**7)
        Q=rng.randint(100,500);R=rng.randint(100,500)
        q=rng.randint(Q+1,2*Q);r=rng.randint(R+1,2*R)
        if gcd(q*r,d)!=1:continue
        g=gcd(d,k*N);m=d//g
        invq=pow(q,-1,d) if d>1 else 0;invr=pow(r,-1,d) if d>1 else 0
        # exact modular reduction
        c=(k*N//g)%m
        assert (k*N*invq*invr)%d == g*((c*(invq%m)*(invr%m))%m)
        Y=N-.5
        G=k*Y/(d*Q*R);M=max(1,ceil(G))
        x=M*Q/q;y=G*R/r
        i=int(x);j=int(y);alpha=x-i;beta=y-j
        assert i<M and j<M and 0<=alpha<1 and 0<=beta<1
        assert abs((i*j+i*beta+j*alpha+alpha*beta)/M - k*Y/(d*q*r))<1e-10
        nn+=1
    print('mixed phase identities',nn)
    # matrix orthogonality for a representative set of composite conductors,
    # including m=1, and all coprime multipliers.
    n=0
    for M in (1,2,3,5,9,12):
        for m in (1,2,4,6,9,15):
            js=np.arange(M);aa=np.arange(m)
            A=np.exp(2j*pi*np.outer(js,js)/M)
            for c in range(m):
                if gcd(c,m)!=1:continue
                B=np.exp(-2j*pi*c*np.outer(aa,aa)/m)
                C=np.kron(A,B)
                assert np.max(np.abs(C@C.conj().T-M*m*np.eye(M*m)))<1e-8
                n+=1
    print('finite tensor orthogonality checks',n)

def primes(P):
    z=bytearray(b'\1')*(P+1);z[:2]=b'\0\0'
    for p in range(2,isqrt(P)+1):
        if z[p]:z[p*p::p]=b'\0'*((P-p*p)//p+1)
    return [p for p in range(2,P+1) if z[p]]

def actual(P):
    pp=primes(P);z=np.zeros(P+1,dtype=bool);z[pp[1:]]=True; m=len(pp)-1
    bins=[]
    for q in pp:
        if q*q<=P:continue
        i=0
        while q*q>P*4**(i+1):i+=1
        while len(bins)<=i:bins.append([])
        bins[i].append(q)
    A=[sum(1/q for q in b) for b in bins];rng=Random(P+41);tests=0;mx=0;where=None
    for i,b in enumerate(bins):
        for j,c in enumerate(bins):
            if 2**(50*(i+j))>P**11:continue # lower product <= P^1.22
            if not b or not c:continue
            x=np.array(b,dtype=np.int64)[:,None];y=np.array(c,dtype=np.int64)[None,:]
            qr=x*y;mask=x!=y
            for K in (5/3,1.68,1.74):
                X=int(P**K)//2*2
                for _ in range(24):
                    N=X+2*rng.randrange(P)
                    ell=N%qr;ok=ell<=P;ell=np.minimum(ell,P)
                    J=int(np.count_nonzero(mask&ok&z[ell]))
                    ratio=J/(m*A[i]*A[j]);tests+=1
                    if ratio>mx:mx=ratio;where=N,i,j,J
    print('P',P,'actual box heights',tests,'max J/H',mx,'at',where)

if __name__=='__main__':
    certificates();phase_checks()
    for P in (10007,100003,1000003):actual(P)
