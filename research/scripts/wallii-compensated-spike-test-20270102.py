import numpy as np
from math import log, exp, sqrt, isqrt
def test(P):
    L=log(P); z=int(exp(sqrt(L)))
    sieve=bytearray(b'\1')*(P+1);sieve[:2]=b'\0\0'
    for p in range(2,isqrt(P)+1):
        if sieve[p]: sieve[p*p::p]=bytes((P-p*p)//p+1)
    ps=np.flatnonzero(np.frombuffer(sieve,dtype=np.uint8))
    lam=np.zeros(P+1)
    rough=np.ones(P+1);rough[0]=0
    factor=1.
    for q in map(int,ps):
        lq=log(q);t=q
        while t<=P:
            lam[t]=lq;t*=q
        if q<=z:
            rough[q::q]=0;factor*=q/(q-1)
    C=factor*rough;G=0.5+(lam-C)/L;G[0]=0.5
    residue=np.arange(1,P+1,dtype=np.int64)
    correction=(lam-C)[1:]/L
    uncmp=lam[1:]/L
    # Normalized max over full APs (not all intervals), subtract expected prime contribution only for uncompensated baseline comparison:
    error=0.;unerror=0.
    for d in range(1,int(L**2)+1):
        b=residue%d
        error=max(error,float(np.max(np.abs(np.bincount(b,weights=correction,minlength=d))))/P)
        unerror=max(unerror,float(np.max(np.abs(np.bincount(b,weights=uncmp,minlength=d))))/P)
    print(f"P={P} z={z} Gmin={G[1:].min():.9f} Gmax={G[1:].max():.9f} spike={L*G[ps[1:]].sum()/P:.9f} APmax={error:.9f} uncompensated={unerror:.9f}")
for P in (10007,100003,1000003):test(P)
