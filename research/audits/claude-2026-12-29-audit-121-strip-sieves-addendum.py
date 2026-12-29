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

# ---- Addenda 7-8 checks (06834b7 BV slabs; cap-26 obstruction) ----
from fractions import Fraction as F
from math import log
K=F(5,3)
dens=lambda s,K=K: 2/(s+F(1,2)-K)
for a,b in [(1.340,1.405),(1.340,1.414)]:
    x=(b+.5-5/3)/(a+.5-5/3); print('BV count',a,b,2*log(x),'mass',2*(b-a)+2*(5/3-.5)*log(x),'K=1.68 count',2*log((b+.5-1.68)/(a+.5-1.68)))
# local density identity (5) check
def phi(n):
    r=n;p=2;m=n
    while p*p<=m:
        if m%p==0:
            r-=r//p
            while m%p==0:m//=p
        p+=1
    if m>1:r-=r//m
    return r
def primes(n): 
    s=[];p=2;m=n
    while p*p<=m:
        if m%p==0: s.append(p)
        while m%p==0: m//=p
        p+=1
    if m>1: s.append(m)
    return s
ok=0
for N in [30,210,2*3*5*7*11*13,1000006]:
    for v in range(1,400,2):
        from math import gcd
        if gcd(v,N)>1: continue
        # C over primes up to 10^4 (truncated), compare ratio
        lhs=1.0; rhs=1.0
        for p in [q for q in range(2,20000) if all(q%r for r in range(2,int(q**.5)+1))]:
            if N%p==0: g=0
            elif v%p==0: g=1/(p-1)
            else: g=1/(p-2)
            lhs*= (1+g)*(1-1/p)
        val=1/(phi(v)*lhs)
        S=2; C2=1
        for p in range(3,20000):
            if all(p%r for r in range(2,int(p**.5)+1)):
                C2*=1-1/(p-1)**2
        S*=C2
        for p in primes(N):
            if p>2: S*=(p-1)/(p-2)
        Fv=1
        for p in primes(v):
            if p>2: Fv*=(p-1)/(p-2)
        r=val/(S/v*Fv); ok+= abs(r-1)<1e-3
        break
print('identity (5) checks ok',ok)
a,b,al,be,f=map(F,['.501','.647','1.295','1.414','.875']); A=b-a;B=be-al
C=1+f*b*(be-b)/(A*B)
print('cap',C,float(C),'mass',float(f*(al+be)/2),'marg',float(f/A+1/a),'BVgap',float(dens(be)-f/B-F(3,5)),'rho bound',float(2*(be-1)/be),'bff8da6 cap',float(2/(1+K-2*al)),'cauchy',float((2*f-F('.49'))**2/F('.49')))
print('t range',float(al-b),float(be-a),'V exp max',float(K-al),'BV a cond',float(al-(K-F(1,2))))

# ---- Addendum 11: ChatGPT height-adaptive certificate (comment 8200653582), run verbatim ----
from fractions import Fraction as F
from math import ceil
D=[F(12078,100000),F(11428,100000),F(11759,100000)]
I=[F(4742,100000),F(5364,100000),F(5042,100000)]
T={105:(551,425,487),110:(407,296,347),112:(331,234,277),
   114:(243,151,192),116:(148,72,107)}
T2={105:(558,430,493),110:(413,301,352),112:(336,238,282),
    114:(247,155,196),116:(152,75,110)}
for S in T:
    C=[F(0)]*3; Ls=[F(0)]*3; M=[F(0)]*3
    for k in range((S-100)*10):
        a=1+F(k,1000); b=a+F(1,1000); x=a-1; y=b-1
        l0=F(9999,10000)-max(F(5,6),3*b/4)
        l1=F(9999,10000)-max(F(84,100),3*b/4)
        assert 0<l1<=l0<F(1,6)
        assert l0<F(5,3)-b
        assert l0<1-max(b-F(1,2),2*b-F(5,3))
        U=(y*y-x*x)*(1-x+F(4,3)*x*x)/a
        L=(y*y-x*x)/((2*b-1)*b)
        for i,B in enumerate([0,16,32]):
            R=lambda v:F(ceil(B*v),B) if B else v
            hi=R(b/2-F(31,100)); lo=R(a/2-F(31,100))
            C[i]+=(2/l0-1)*hi*U
            Ls[i]+=lo**2*L; M[i]+=hi*U/l1**2
    for d,table in [(3000,T),(10000,T2)]:
        for i,k in enumerate(table[S]):
            c=F(k,1000); J=I[i]-Ls[i]
            g=D[i]-C[i]-F(3,d-2)-F(2,10000)
            slope=F(699,1000)-M[i]
            assert g>0 and J>0 and g*g>c*J/2
            assert slope>0 and slope*slope*c*J/2>(c/16)**2
print('all asserts passed')

# ---- Addendum 13: translated cap-26 obstruction (comment 8202138357), run verbatim ----
from fractions import Fraction as F
a,b,al,be,f=map(F,['.501','.6454','1.291','1.4099','.866'])
A=b-a; B=be-al; K=F(5,3)
C=lambda s:1+f*b*(s-b)/(A*B)
d=f*b/(A*B); D=lambda s:1+K-2*s
mass=f*(al+be)/2
U=lambda s:F(119,125)*2/(s+F(1,2)-K)+F(6,125)*2/(s+F(1,2)+F(1,2500)-K)
assert al>2*b and be<F('1.410') and be-a<F('.93') and al>F('1.29')
assert mass>F(7,6) and C(be)<26 and f/A+1/a<8
assert C(al)*D(al)<2 and d*D(al)-2*C(al)<0
assert U(be)-f/B-F(3,5)>0 and 2*(be-1)/be<F(3,5)
assert K-be>F('.252') and K-al<F('.4')
assert F('.252')/250-F(251,4*250**2)-F('.000001')>F('.000002')
al,be=F('1.295'),F('1.414')
def logs(r,n=30):
    z=(r-1)/(r+1)
    lo=2*sum((z**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    return lo,lo+2*z**(2*n+1)/((2*n+1)*(1-z*z))
def calc(th):
    c=K-th; l,h=logs((be-c)/(al-c))
    return 2*l,2*h,2*(be-al)+2*c*l,2*(be-al)+2*c*h
l,h,ml,mh=calc(F('.59188')); assert h<1 and ml>F(7,6)
l,h,ml,mh=calc(F('.59189')); assert h<1 and mh<F(7,6)
print('ok')

# ---- Addenda 15-16: independent quadrature of the adaptive-5/8 envelope (old and asymmetric-split versions) ----
from math import log
from scipy.integrate import quad
Th,be,K1=5/8,.5,1.68
def Ustar(w,new):
    D=2/(Th-w)
    if w<Th/2:
        c=(Th-w)/2 if new else Th/3; Fv=2/w
    else:
        c=max(Th/3,Th-w,(3*w-be)/2); Fv=2/(be-w)
    return D+log(w/c)*(Fv-D)
for new in (0,1):
    m=quad(lambda w:Ustar(w,new),.266,.385,points=[.3125,.35],limit=200)[0]
    t=quad(lambda w:(K1-w)*Ustar(w,new),.266,.385,points=[.3125,.35],limit=200)[0]
    print('asym' if new else 'old', m, t, t-7/6)
