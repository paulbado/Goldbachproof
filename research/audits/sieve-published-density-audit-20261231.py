"""Exact endpoint certificate for the published-source density repair.
Finite stress tests supplement, but never replace, the analytical inequalities.
"""
from fractions import Fraction as F
from itertools import product
K0,K1=F(5,3),F('1.68')
theta_eps=F('.00001')
density_eps=F('.000001')
theta=K1-1+theta_eps
s0=F('1.2909')
lam=F('.0599')
D=theta+2*lam
D0=theta+F('.002')
h0=F('.09'); h1=F(3,14); h2=F(1,4)
# Near-one pure-log hybrid Montgomery.
assert F(5,3)*theta/(1-h0)-s0 < -F('.045')
assert -1+F(10,3)*h0/(1-h0)<-F('.67')
# Backup fixed-modulus Jutila Eq.1.1, summed over conductors.
assert -F(1,6)+F(5,3)*h0/(1-h0)<-F('.0018')
# k=3 cofactor guard and other balanced analytic margins.
assert 2*K0-3*F('1.3604')+1-theta_eps-3*lam>F('.0724')
assert F(3,2)*F('.6107')-D>F('.116')
assert K0-F('.6802')-lam-D>F('.126')
assert K0-F('1.3604')-lam-F('.1')>F('.146')
assert F('.6107')-F('.1')-2*lam>F('.39')
assert F('.6107')-D/2>F('.21')
# HB density for h0<=h<=3/14; use actual D max, negative a coefficient.
assert -1+F(10,3)*h1 <= -F(2,7)
assert h0*(F(5,3)*theta-s0)+F(5,6)*D*density_eps < -F('.014')
assert h0*(F(5,3)*D0-s0)+F(5,6)*D0*density_eps < -F('.0138')
# High-t, small corner: global 12/5 density away from h=0.
assert 3*(K0-F('1.4141')-F('.001'))-D0>F('.072')
assert h1*(2*D0-F('1.365'))+F(5,6)*D0*density_eps < -F('.000209')
assert h1*(F(9,5)*D0-s0)+F(3,4)*D0*density_eps < -F('.0135')
assert h1*(F(9,5)*D0-F('1.365'))+(D0-2*(K0-F('1.365')-F('.001')))/4+F(3,4)*D0*density_eps < -F('.009')
# Balanced, h>=3/14, k=2 no positive-part contribution.
assert h1*(F(9,5)*theta-s0)+F('.08')*lam+F(3,4)*D*density_eps < -F('.0095')
assert F('.3')*(F(9,4)*theta/F('1.3')-s0)+lam/2+F(3,4)*D*density_eps < -F('.0042')
# Balanced, D>2z. Endpoint convexity of h*(7-4h)/(4-6h).
A=lambda h:(7-4*h)/(4-6*h)
assert 2*h1*A(h1)-1<0 and h1*A(h1)-h1>0
assert h1*(A(h1)*theta-K1)+D*density_eps < -F('.030')
quarter=F('.35')*K1-F('.6')+F('.6')*theta_eps+F('.2')*lam+D*density_eps
assert quarter == -F(1320019,10**11)
assert 3*D/(1+h2)**2-K0+lam < -F('.071')
# Stress-test both domains at fixed branch boundaries and grid interior.
hs=sorted(set([F(i,100) for i in range(51)]+[h0,h1,h2]))
def density(h,K,a):
    D=K-1+theta_eps+2*a
    if h<=h0:return 2*h*D/(1-h)
    if h<=h1:return (2*h+density_eps)*D
    if h<h2:return (3*h/(2-3*h)+density_eps)*D
    return 3*h*D/(1+h)
def E(h,k,K,a,x,s):
    D=K-1+theta_eps+2*a
    z=K-s-x
    return -a-x-h*s+(1-F(1,2*k))*density(h,K,a)+max(0,D-k*z)/(2*k)
count=0
for envelope,lam_,end_s in [('balanced',lam,F('1.3604')),('high small',F('.001'),F('1.4141'))]:
    for i,j,p,q in product(range(5),range(9),range(5),range(5)):
        K=K0+(K1-K0)*F(i,4); s=s0+(end_s-s0)*F(j,8)
        a=lam_*F(p,4); x=(lam_-a)*F(q,4)
        for h in hs:
            assert min(E(h,2,K,a,x,s),E(h,3,K,a,x,s))<=0,(envelope,K,s,a,x,h)
            count+=1
# Closed-form I-band integration; no floating point in strict assertions.
def log_bounds(x,n=18):
    r=(x-1)/(x+1)
    assert 0<=r<1
    L=2*sum(r**(2*k+1)/(2*k+1) for k in range(n))
    return L,L+2*r**(2*n+1)/((2*n+1)*(1-r*r))
a,b,T=F('1.291'),F('1.414'),F('.6801')
M,C=F(20000,1599),F(20000,599)
assert M<C and T+F(1,2)<a<2*T<b
la,ua=log_bounds(2*a-1); lb,ub=log_bounds(2*b-1)
lT,uT=log_bounds(T/(a-T))
Ilo=((2*b-1)*(lb-1)-(2*a-1)*(ua-1))/2
Ihi=((2*b-1)*(ub-1)-(2*a-1)*(la-1))/2
Jlo=2*T-a-(a-T)*uT; Jhi=2*T-a-(a-T)*lT
Wlo=M*Ilo+(C-M)*Jlo; Whi=M*Ihi+(C-M)*Jhi
assert F('.895674343104')<Wlo<Whi<F('.895674343105')
assert F(7,6)-Whi>F('.270992323561')
print('Verified fixed endpoint margins, stress tuples:',count)
print('E* quarter upper',float(quarter))
print('I-band capped mass upper',float(Whi),'strict gap',float(F(7,6)-Whi))
