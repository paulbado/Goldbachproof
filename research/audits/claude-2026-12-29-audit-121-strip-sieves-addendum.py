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

# ---- Addendum 5 check (bff8da6) ----
from fractions import Fraction as F
from math import ceil, sqrt
D0={0:F('.12078'),16:F('.11428'),32:F('.11759')}; I2={0:F('.04742'),16:F('.05364'),32:F('.05042')}
R=lambda B,x: x if B==0 else F(ceil(B*x),B)
rows={'1.05':('.54','.42','.48'),'1.10':('.39','.28','.33'),'1.12':('.31','.22','.26'),'1.14':('.23','.14','.18'),'1.16':('.13','.06','.09')}
for S,cs in rows.items():
    n=int(round((F(S)-1)*1000)); out=[]
    for B,c in zip((0,16,32),map(F,cs)):
        C=F(0);Lm=F(0)
        for j in range(n):
            a=1+F(j,1000); b=a+F(1,1000); x,y=a-1,b-1
            lam=F('.999')-max(F('.84'),F(3,4)*b)
            # check margins (1) at K in [5/3,1.68], u<=s/2, t<=s-.5
            assert lam<F(1,6) and lam < 1-max(F('1.68'),F(3,2)*b)/2 and lam < 1-max(b-F(1,2),2*b-F(5,3)) and lam<F(5,3)-b
            U=(y*y-x*x)*(1-x+F(4,3)*x*x)/a; Lab=(y*y-x*x)/((2*b-1)*b)
            C+=(2/lam-1)*R(B,b/2-F('.31'))*U; Lm+=R(B,a/2-F('.31'))**2*Lab
        q=D0[B]-C-F('.0013'); g=q*q-c*(I2[B]-Lm)/2
        der=F('.699')-c/(16*F(sqrt(float(c*(I2[B]-Lm)/2))))
        out.append((round(float(C),6),round(float(Lm),6),q>0 and g>0, round(float(g),7), der>0))
    print(S,out)

# ---- Addendum 6 check (cap-46 obstruction) ----
from fractions import Fraction as F
a,b,al,be,f,c=map(F,['.501','.669','1.340','1.414','.88','.25'])
A=b-a; B=be-al
U=lambda s:1+f*a*(s-a)/(A*B)*(1-c+2*c*(s-al)/B)
M=max(U(al+B*F(j+1,100))*(2-al-B*F(j,100)-a) for j in range(100))
C=1+f*b*(be-b)/(A*B)*(1+c)
print('M',float(M),'cap',float(C),C)
print('mass',float(f*(al+B*(F(1,2)+c/6))),'marg',float(f/A+1/a),'burg',float(F('.252')/250-F(251,4*250**2)-F('.000001')),'cauchy',float((2*f-F('.49'))**2/F('.49')))
print('t range',float(al-b),float(be-a),'cofactor exp',float(F(5,3)-be))
# brute max of C(u,s) over grid and integral of g
import itertools
g=lambda s:(1-c)+2*c*(s-al)/B
print('max C grid',max(float(1+f*u*(s-u)*g(s)/(A*B)) for u in [a+A*F(i,200) for i in range(201)] for s in [al+B*F(j,200) for j in range(201)]))
print('2s-K at s=al,K=5/3:',float(2*al-F(5,3)),'-> bff8da6 E2 level 1-max(t,2s-K) <=',float(1-(2*al-F(5,3))))
# derivative check of u(s-u)(2-s-u) negative on grid
print('max deriv',max(float((s-2*u)*(2-s-u)-u*(s-u)) for u in [a+A*F(i,100) for i in range(101)] for s in [al+B*F(j,100) for j in range(101)]))
