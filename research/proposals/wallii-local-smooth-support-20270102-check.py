"""Finite diagnostic for parity/localized-energy transfer. No asymptotic certification."""
from math import log, sqrt
from random import Random
import numpy as np

rng = Random(2027010210)

def primes_to(p):
    a = bytearray(b'\1')*(p+1)
    a[:2] = b'\0\0'
    for j in range(2,int(p**.5)+1):
        if a[j]:
            a[j*j:p+1:j] = b'\0'*((p-j*j)//j+1)
    return [q for q in range(2,p+1) if a[q]]

def smooth_flags(x,d,primes):
    # n in (x,x+d], return flags for all n, not just odd.
    vals=np.arange(x+1,x+d+1,dtype=np.int64)
    for q in primes:
        ix=np.arange((-x-1)%q,d,q)
        if not len(ix):
            continue
        while True:
            divisible=ix[vals[ix]%q==0]
            if not len(divisible):
                break
            vals[divisible]//=q
            ix=divisible
    return vals==1

def convolve(a,b,M):
    z=np.fft.irfft(np.fft.rfft(a,M)*np.fft.rfft(b,M),M)
    out=np.rint(z).astype(np.int64)
    assert np.max(abs(z-out))<1e-6
    return out

def first_even(p):
    n=(int(p**(5/3))//2)*2
    while n**3<p**5:
        n+=2
    return n

counts=0; max_density=0; max_relation_slack=0
for p in (103,509,2039,8191,32749):
    primes=primes_to(p)
    assert primes[-1]==p
    for local in (True,False):
        for t in range(8):
            H=2*rng.randrange(2,max(3,p//4))
            A=H//2+1
            W=H if local else p-3
            B=W//2+1
            R=p
            L=p-W
            M=A+B-1
            # first balanced n; ensure cluster stays in sector exactly
            n=first_even(p)
            while (n+H)**25>p**42 and H>=2:
                H-=2; A=H//2+1
                if local: W=H;B=W//2+1;L=p-W
                M=A+B-1
            assert (n+H)**25<=p**42
            assert n**3>=p**5
            x=n-p-1; d=2*M
            assert x%2==0 and n+H-L==x+d-1
            strict=smooth_flags(x,d,primes[:-1])
            weak=smooth_flags(x,d,primes)
            half=smooth_flags(x//2,M,primes)
            assert int(np.sum(weak[::2]))==int(np.sum(weak)-np.sum(half))
            assert int(np.sum(half))==int(np.sum(weak[1::2]))
            S=strict[::2]
            assert 0<=int(np.sum(weak[::2])-np.sum(S))<=M//p+1
            max_density=max(max_density,float(np.mean(S)))
            lab=np.zeros(B,dtype=np.int64)
            for i in primes:
                if L<=i<=R and i%2:
                    lab[(R-i)//2]=1
            m=int(sum(lab))
            assert m>0
            E=np.array([int(rng.random()<.3) for _ in range(A)],dtype=np.int64)
            E[0]=1;E[-1]=1;h=int(sum(E))
            U=np.ones(A,dtype=np.int64)
            r=convolve(E,lab,M);r0=convolve(U,lab,M)
            assert sum(r)==h*m and sum(r0)==A*m
            # direct integer overlap count for uniform slot model
            s=min(A,B);tt=max(A,B)
            ideal=convolve(U,np.ones(B,dtype=np.int64),M)
            assert int(np.dot(ideal,ideal))*3==3*s*s*tt-s**3+s
            if local: assert 3*int(np.dot(ideal,ideal))==2*A**3+A
            mu=np.sum(r[S])/(h*m)
            BV=M*np.dot(r0,r0)/(A*A*m*m)
            Ehat=np.fft.fft(E,M)/h;Uhat=np.fft.fft(U,M)/A
            rho=max(abs(Ehat[1:]-Uhat[1:]))
            if np.sum(S)>0:
                kap=M/int(np.sum(S))
                lhs=sqrt(max(0,kap*mu*mu-1))
                rhs=sqrt(max(0,BV-1))+rho*sqrt(M/m-1)
                assert lhs<=rhs+1e-9
                max_relation_slack=max(max_relation_slack,rhs-lhs)
            else: assert mu==0
            counts+=1
k=1/(1-log(5/3))
assert 0.48917<1/k<.48918
assert .4445<sqrt(k-1)-sqrt(1/3)<.4446
assert .8447<sqrt((1+(sqrt(1/3)+.1)**2)/k)<.8448
print(f"{counts} actual-prime local/full clusters; all checks passed; max observed finite odd smooth density {max_density:.9f}; max R_V RHS-LHS {max_relation_slack:.9f}")
print("These finite label windows are below the asymptotic P^.96 regime when H<=P/2; tests do not establish Younis's theorem or quantitative P0.")
