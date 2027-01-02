"""Exploratory finite check of ordered core-pair variance.
No numerical result here establishes the asymptotic theorem.
Requires numpy and scipy. Convolution rounded to nearest integer.
"""
import math
import numpy as np
from scipy.signal import fftconvolve

def primes(P):
    a=np.ones(P+1,dtype=np.bool_);a[:2]=False
    for p in range(2,math.isqrt(P)+1):
        if a[p]:a[p*p::p]=False
    return np.nonzero(a)[0].tolist()

def main(P,delta=.05):
    pp=primes(P); labels=pp[1:]; m=len(labels)
    X=int(math.ceil(P**(5/3))); lo=X-P; hi=2*X
    ns=np.arange(X+(X%2),2*X+1,2,dtype=np.int64); L=math.log(P)
    A=[];qs=[];Q=[]
    for q in pp:
        if q*q<=P:continue
        i=0
        while q*q>P*4**(i+1):i+=1
        while len(qs)<=i:A.append(0.);qs.append([]);Q.append(math.sqrt(P)*2**len(Q))
        A[i]+=1/q;qs[i].append(q)
    mask=np.zeros(P+1); mask[labels]=1
    V=np.zeros(ns.size); Vlow=np.zeros(ns.size); maxerr=0.; meanvar=0.; maxdirect=0
    for i,qi in enumerate(qs):
        for j,qj in enumerate(qs):
            if Q[i]*Q[j]>2*X*P**(-delta):continue
            mu=A[i]*A[j]
            if not mu:continue
            F=np.zeros(hi-lo+1)
            for q in qi:
                for r in qj:
                    if q==r:continue
                    d=q*r;st=(-lo)%d
                    if st<len(F):F[st::d]+=1
            raw=fftconvolve(F,mask)[ns-lo]
            J=np.rint(raw).astype(np.int64)
            maxerr=max(maxerr,float(np.max(np.abs(J-raw))))
            for t in (0,ns.size//2,ns.size-1):
                n=int(ns[t])
                direct=sum((n-l)%(q*r)==0 for l in labels for q in qi for r in qj if q!=r)
                maxdirect=max(maxdirect,abs(direct-int(J[t])))
            dif=J/m-mu
            eligible=Q[i]*Q[j]<=ns*P**(-delta)
            part=eligible*np.maximum(0,dif)**2/mu
            V+=part
            # Fixed low-product strip at D=P^((5/3+1)/2-.10).
            if Q[i]*Q[j]<=P**(4/3-.10):Vlow+=part
            meanvar+=float(np.mean(dif*dif))
    assert maxerr<1e-6 and maxdirect==0
    print('P',P,'X',X,'heights',len(ns),'mean(sum absolute square)',round(meanvar,8),
          'mean V',round(float(V.mean()),8),'max V',round(float(V.max()),6),
          'fraction V>.39',round(float(np.mean(V>.39)),6),
          'low mean',round(float(Vlow.mean()),8),'low fraction >.10',round(float(np.mean(Vlow>.10)),6),
          'FFT error',maxerr,flush=True)
if __name__=='__main__':
    for P in (101,211,503,1009,2003):main(P)
