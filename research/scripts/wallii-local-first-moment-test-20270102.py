import numpy as np
from math import isqrt, log
from random import Random

def primes(n):
    a=bytearray(b'\1')*(n+1); a[:2]=b'\0\0'
    for i in range(2,isqrt(n)+1):
        if a[i]: a[i*i::i]=bytes((n-i*i)//i+1)
    return np.array([i for i in range(2,n+1) if a[i]],dtype=np.int64)

def ceiling_root(P,a,b):
    L,R=0,P*P
    while R-L>1:
        x=(L+R)//2
        if x**b>=P**a:R=x
        else:L=x
    return R

rng=Random(20270102)
for P in (1009,5003,10007,50021):
    ps=primes(P); lab=ps[1:]; high=ps[ps*ps>P]
    indicator=np.zeros(P+1);indicator[lab]=1
    size=1<<(3*P+1).bit_length()
    xhat=np.fft.rfft(indicator,size)
    for aa,bb in ((5,3),(9,5),(19,10)):
        N0=ceiling_root(P,aa,bb);N0+=N0%2
        nmin=N0-P
        F=np.zeros(2*P)
        for q in map(int,high):
            F[(-nmin)%q::q]+=log(q)
        vals=np.fft.irfft(xhat*np.fft.rfft(F,size),size)[P:2*P:2]/P
        # Compare random heights with direct integer divisibility (floating log weights only).
        for j in rng.sample(range(len(vals)),min(4,len(vals))):
            N=N0+2*j
            fs=np.zeros(P+1,dtype=float)
            for q in map(int,high):
                fs[N%q::q]+=log(q)
            direct=np.sum(fs[lab])/P
            assert abs(direct-vals[j])<1e-11
        print(f"P={P} K={aa}/{bb} block={N0} even={len(vals)} mean={vals.mean():.7f} std={vals.std():.7f} min={vals.min():.7f} max={vals.max():.7f}")
