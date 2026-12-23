"""NumPy check of dual-shifts (3)-(4), not a uniform error estimate."""
from math import gcd,sqrt,pi
from cmath import exp
import numpy as np
from functools import lru_cache
def w(x):
    u=(x-1.5)*2
    return exp(1-1/(1-u*u)).real if abs(u)<1 else 0
@lru_cache(None)
def kl(A,M):
    z=np.zeros(M,complex)
    for r in range(M):
        if gcd(r,M)==1:z[r]=exp((2j*pi)*((A*pow(r,-1,M))%M)/M)
    return np.fft.ifft(z)*M
def actual(B,M,Q):
    return sum(w(q/Q)*exp((2j*pi)*((B*pow(M,-1,q))%q)/q) for q in range(Q,2*Q) if gcd(M,q)==1)
def dual(B,M,Q):
    J=abs(B)/Q**2
    s=1 if B>0 else -1
    def one(y):
        z=y/J
        a=w(1/sqrt(z))/(sqrt(2)*z**.75)
        return sqrt(Q/J)*kl(-B%M,M)[(-s*y)%M]/sqrt(M)*a*exp(2j*pi*s*(.125+2*sqrt(abs(B)*y)/M))
    return sum(one(y) for y in range(1,int(J)+1))
for Q in [100,200,400,800,1600,3200]:
    ratios=[]
    for J in [20,40,80,160]:
        for a in (1,3,11):
            for M in [15,21,35,77,105]:
                for sign in [-1,1]:
                    B=sign*(J*Q**2+a)
                    X=actual(B,M,Q)
                    Y=dual(B,M,Q)
                    V=abs(B)/M/Q
                    ratios.append(abs(X-Y)/sqrt(Q*J))
                    assert abs(X-Y)/sqrt(Q*J)*V<5
    print(Q,len(ratios),'max normalized discrepancy',max(ratios), 'median',np.median(ratios))
