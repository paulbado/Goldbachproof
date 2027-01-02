"""Finite diagnostics only: clipped-factor moments and actual-prime interval baseline.

This does NOT test asymptotic endpoint constants at their (unknown) eventual
threshold; all strict arithmetic checks concern actual odd coordinates/factors,
CRT counts and finite inequalities. NumPy float64 used for logs/FFT.
"""
import math
from fractions import Fraction as Q
import numpy as np

# Exact rational constant certificate
t=Q(3,7)
lo=2*sum(t**(2*k+1)/Q(2*k+1) for k in range(6))
hi=lo+2*t**13/(13*(1-t*t))
assert Q(916,1000)<lo<hi<Q(917,1000)
a=Q(573,1000); ml=Q(3832,10000); vu=Q(5668,100000)
gap=Q(5,3)*a-1+(1-a)*ml
assert gap>0 and gap*gap>vu*a*(1-a)
assert Q(573,1000)*(1+Q(1,200))<Q(76,100)**2

def prime_sieve(n):
    s=np.ones(n+1,dtype=bool); s[:2]=False
    for p in range(2,math.isqrt(n)+1):
        if s[p]: s[p*p::p]=False
    return s,np.flatnonzero(s)

rng=np.random.default_rng(2027010210)
num_intervals=num_energy=num_crt=num_coeffs=0
max_smooth=0.; exact_alpha_gain=[]; baselines=[]
for P in [101,1009,10007,100003,500009]:
    sieve,primes=prime_sieve(P); assert sieve[P]
    labels=primes[(primes>=3)&(primes<=P)]; m=len(labels); L=math.log(P)
    small=labels[labels<=math.isqrt(P)]
    weights=np.minimum(np.log(small),L/5)
    B=sum(weights); mu0=sum(weights/small); v0=sum(weights**2/small*(1-1/small))
    for H in [0,2*max(1,int(P**(2/15))//2),2*(int(P**.4)//2),2*(int(P**.8)//2),2*(P//4),P-1]:
        assert H%2==0 and 0<=H<=P-1
        A=H//2+1; M=A+(P-1)//2-1
        # Pick min height even and sector containing max height
        Nmin=2*int((P**(5/3)+(P**1.68-P**(5/3)-H)/2)//2)
        if Nmin<P**(5/3): Nmin+=2
        if Nmin+H>P**1.68: continue
        Y=Nmin-P; X=Nmin+H-3
        n=np.arange(Y,X+1,2,dtype=np.int64); assert len(n)==M
        F=np.zeros(M); T=np.zeros(M); rem=n.copy(); hitP=np.zeros(M,dtype=bool)
        for p in labels:
            p=int(p); lp=math.log(p)
            power=p
            while power<=X:
                off=(-Y*pow(2,-1,power))%power
                T[off::power]+=lp
                if power==p:
                    if p<=math.isqrt(P):
                        F[off::power]+=min(lp,L/5)
                        realcount=len(F[off::power])
                        assert abs(realcount-M/p)<=1
                        num_coeffs+=1
                    if p==P: hitP[off::p]=True
                rem[off::power]//=p
                power*=p
        S=(rem==1)&~hitP
        assert np.max(np.abs(T[S]-np.log(n[S])),initial=0.)<=1e-10
        assert np.min(T-F)>=-1e-10
        am=float(S.mean()); max_smooth=max(max_smooth,am)
        fm=float(F.mean()); vv=float(((F-fm)**2).mean()); beta=float(T.mean())
        assert abs(fm-mu0)<=B/M+1e-10
        assert vv<=v0+B*B/M+2*mu0*B/M+1e-10
        assert abs(float((F**2).mean())-(mu0**2+v0))<=B*B/M+1e-10
        assert am*math.log(Y)<=beta-(1-am)*fm+math.sqrt(am*(1-am)*vv)+1e-10
        assert am*math.log(Y)<=beta-(1-am)*(mu0-B/M)+math.sqrt(am*(1-am)*(v0+B*B/M+2*mu0*B/M))+1e-10
        # Additional random exact pair CRT checks (no averaging)
        for _ in range(32):
            if len(small)<2: break
            q,r=map(int,rng.choice(small,size=2,replace=False)); qr=q*r
            count=int(np.count_nonzero(n%qr==0))
            off=(-Y*pow(2,-1,qr))%qr
            expected=max(0,1+(M-1-off)//qr)
            assert count==expected and abs(count-M/qr)<=1
            num_crt+=1
        # Compute root of the *exact* basic mean/variance support bound for comparison
        lo2,hi2=0.,min(1.,beta/math.log(Y))
        for _ in range(50):
            z=(lo2+hi2)/2
            if z*math.log(Y)<=beta-(1-z)*fm+math.sqrt(z*(1-z)*vv): lo2=z
            else: hi2=z
        assert am<=hi2+1e-10
        exact_alpha_gain.append(min(1.,beta/math.log(Y))-hi2)
        # Actual prime-label baseline. Set U=0..A-1, I=(i-1)/2 mod M.
        U=np.zeros(M); U[:A]=1.
        I=np.zeros(M); I[((labels-1)//2)%M]=1.
        F0=np.fft.fft(U)/A; Fi=np.fft.fft(I)/m
        # b in [-Bprime,A-2], x= -2b+2A-1, odd 3..P+H.
        xp=np.arange(3,P+H+1,2,dtype=np.int64)
        pref=np.cumsum(sieve,dtype=np.int64)
        count=pref[np.clip(xp,0,P)]-pref[np.clip(xp-2*A,0,P)]
        count-=((xp>=2)&(xp-2*A<2)).astype(np.int64)
        assert len(count)==M and count.sum()==A*m
        B0=(M/(A*A*m*m))*float(np.dot(count,count))
        spec=np.sum(abs(F0*Fi)**2)
        assert abs(B0-spec)<=2e-9
        avg=A*m/M
        assert abs(B0-1-(M/(A*A*m*m))*np.sum((count-avg)**2))<=2e-9
        compare=2*A/L
        assert B0-1<=(M/(A*A*m*m))*np.sum((count-compare)**2)+2e-9
        baselines.append((P,H,B0))
        # Actual cluster relative criterion: smooth rows on this exact parent interval.
        for _ in range(4):
            k=min(A,max(2,A//4),64)
            if A==1: e=np.array([0])
            elif k==2: e=np.array([0,A-1])
            else: e=np.sort(np.concatenate(([0,A-1],rng.choice(np.arange(1,A-1),k-2,replace=False))))
            # E labels are Nmin+2e
            vals=(Nmin+2*e[:,None]-labels[None,:]-Y)//2
            mup=float(np.mean(S[vals]))
            Et=np.zeros(M); Et[e]=1
            Fe=np.fft.fft(Et)/len(e)
            rho=float(np.max(abs(Fe[1:]-F0[1:])))
            lhs=math.sqrt(max(0,mup*mup/am-1)) if am>0 else 0.
            rhs=math.sqrt(max(0,B0-1))+rho*math.sqrt(M/m-1)
            assert lhs<=rhs+2e-9
            num_energy+=1
        num_intervals+=1
print("Exact rational log/margin certificates OK.")
print(f"{num_intervals} actual intervals, {num_coeffs} low-divisor counts, {num_crt} pair CRT counts, {num_energy} actual-cluster energy checks.")
print(f"Max actual smooth support fraction={max_smooth:.8f}; exact mean/variance support cap improvement over exact Markov ranges {min(exact_alpha_gain):.8g}..{max(exact_alpha_gain):.8g}.")
for P,H,B0 in baselines[-6:]: print(f"P={P}, H={H}, actual B0={B0:.9f}")
