from fractions import Fraction as F
from math import ceil, sqrt, log
import scipy.integrate as si
for B,D,I,cu,c in [(0,'.12078','.04742','.046','.22'),(16,'.11428','.05364','.0513','.14'),(32,'.11759','.05042','.0494','.17')]:
    D,I,cu,c=map(F,(D,I,cu,c)); C=F(0); J=F(0); mins=[9]*4; Ctrue=0
    for j in range(100):
        a=1+F(j,1000); b=a+F(1,1000)
        l=(F(1319,1000)-b)/3-F(1,1000)
        ms=[F(5,4)-b-l,(3-F('1.68')-b-3*l-F('.001'))/2,1-b+(F(2,3)-l)/2,F(5,3)-b-l]
        mins=[min(x,float(y)) for x,y in zip(mins,ms)]
        w=b/2-F('.31')
        if B: w=F(ceil(B*w),B)
        mass=(b-1)**2-(a-1)**2
        U=mass/a*(1-(a-1)+F(4,3)*(a-1)**2)
        tm=si.quad(lambda s: log(2*s-1)/s,float(a),float(b))[0]
        assert tm<=float(U)+1e-15 and tm>=float(mass/(b*(2*b-1)))-1e-15
        C+=w*(2/l-1)*U; J+=F('.19')**2*mass/(b*(2*b-1)); Ctrue+=float(w*(2/l-1))*tm
    q=D-cu-F('.0013')
    print(B,float(C),Ctrue,float(J),[round(m,5) for m in mins],float(q*q-c*(I-F('.00029'))/2), float(.699-c*.25/(4*F(sqrt(float(c*(I-F('.00029'))/2))))))
import numpy as np
rng=np.random.default_rng(1)
def psi(u): 
    out=np.zeros_like(u); m=np.abs(u)<1; out[m]=np.exp(-1/(1-u[m]**2)); return out
from scipy.integrate import quad
Ipsi=quad(lambda u: np.exp(-1/(1-u*u)),-1,1)[0]
for A,B,Cc in [(100,100,400),(200,200,800),(300,300,1500)]:
    N=A*B*Cc*2.25; P=N**0.6
    xs=np.arange(A,2*A); ys=np.arange(B,2*B)
    worst=0
    for trial in range(6):
        a=rng.choice([-1,1],len(xs)); b=rng.choice([-1,1],len(ys))
        if trial==0: a[:]=1;b[:]=1
        tot=0
        for i,x in enumerate(xs):
            for j,y in enumerate(ys):
                xy=x*y; z0=int((N-P)/xy); z1=int((N+P)/xy)+1
                z=np.arange(z0,z1+1)
                tot+=a[i]*b[j]*(psi((N-xy*z)/P).sum()-P/xy*Ipsi)
        worst=max(worst,abs(tot))
    print(A,B,Cc,"N",int(N),"sqrtN",round(N**.5),"AB",A*B,"worst err",round(worst,1),"err/sqrtN",round(worst/N**.5,3))
# 4a781f8 level table
from fractions import Fraction as F
for K,l0,l,wc in [('1.68','.155','.104','.107'),('1.75','.120','.080','.085'),('1.79','.100','.067','.070'),('1.90','.045','.030','.035'),('1.98','.009','.006','.007')]:
    K,l0,l,wc=map(F,(K,l0,l,wc))
    m=[1-K/2-l0, 1-K/2-F(3,2)*l, wc-l, 1-K/2-wc/2-l]
    print(float(K),[float(x) for x in m], float(max(2/l0,8/l**2)))
