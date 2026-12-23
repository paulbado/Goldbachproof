"""Independent numerical checks for the audit of #93, #95 (+ exact-products,
adaptive-cutoffs, 13:36 relaxed paths), #96 (+ supplement) and #97 (+ mean-rectangles).
Re-implemented from the statements in the notes, not copied from their companions."""
import math
from fractions import Fraction as Fr

# ---- #93 block exponents (t=.98, K=5/3, Delta=.05, eta=.001)
t,K,De,eta=Fr(49,50),Fr(5,3),Fr(1,20),Fr(1,1000)
z=1-K/6-t/2+De; h=z+t-1; r=h+eta; u=h+r; m=2*r+1-t-eta; j=K+u-2*t
assert (z,h,r,u,m,j)==(Fr(127,450),Fr(59,225),Fr(2369,9000),Fr(4729,9000),Fr(4909,9000),Fr(2089,9000))
assert j<6*De+2*eta and j+u-t<0 and j<m          # flat-twist hypotheses, e0<=j<.302
assert t-Fr(78,100)-2*h==-Fr(73,225)              # saving 73/225 at D=P^.78
assert 2*h-t-m+Fr(132,100)>Fr(31,100)
print("#93 ok")

# ---- #95 inverse sampling, m=.661
m=.661;e0=1e-4;a=(1+m)/2-e0;K=5/3;worst=0
for i in range(3200):
    lo,hi=i*1e-4,(i+1)*1e-4
    d=8 if hi<=.08+1e-12 else 5 if hi<=.13+1e-12 else 3 if hi<=.21+1e-12 else 2
    z0=min(.425,1/3+lo*(1-1/(2*d))-3*e0); r0=m-hi
    Z=lambda t:4/3+3*r0-3*t-3*e0
    v=max(a,5/18+r0-e0); w=max(a,4/9+r0-z0/3-e0)
    if w>a:
        assert r0>=.51
        cost=a+4*(v-a)+(2/3)*math.log(Z(v)/z0)+2*(1-w)/z0
    else: cost=a+2*(1-a)/z0
    worst=max(worst,cost)
    for c in (lo,hi):
        f=m-c/(2*d); rr=m-c
        assert z0<f and rr<=f and 2*z0<1/3+f and z0+rr<1/3+f and d*c<K-1 and c+z0+1-K<c/(2*d)
lam=lambda t:min(m/2-e0+1-max(t,K/2),.32-e0+2-2*max(t,K/2)); b=1.32-m/2
light=a+2*(K/2-a)/lam(K/2)+2*math.log(lam(K/2)/lam(b))+math.log(lam(b)/lam(1))
assert worst<1.628519 and light<1.660054 and 1-light/K>.003
print("#95 ok",worst,light)

# ---- exact-products table and 13:36 relaxed variant
bands=[(1.668,.650),(1.690,.660),(1.710,.666),(1.750,.690),(1.800,.720),(1.850,.750),(1.900,.780),(1.950,.810),
       (2.000,.840),(2.025,.850),(2.050,.875),(2.075,.910),(2.100,.940),(2.125,.965),(2.150,.980),(2.170,.990)]
def cell(k,K,m,lo,hi,relaxed=False):
    a=(1+m)/2-1e-4
    if relaxed:
        bb=lambda c,d:max(c/(2*d),((d+1)*c-(k-1))/(2*d))
        d=min(range(1,31),key=lambda d:(bb(lo,d),d))
        z0=min(.499,(2-K+m)/2-.0003,2-K+lo-bb(lo,d)-.0005); lossf=lambda c:max(bb(c,d),c+z0+1-k)
    else:
        d=1 if lo>=.37-1e-12 else min(10,math.floor((k-1-2/30000)/hi)); assert d>=1 and d*hi<k-1
        z0=min(.499,(2-K+m)/2-.0003,2-K+lo*(1-1/(2*d))-.0005); lossf=lambda c:max(c/(2*d),c+z0+1-k)
    r0=m-hi; A=3-3*K+2*k+3*r0-.0006; cl=lambda x:min(1,max(a,x))
    v=cl((A-.5)/3); w=cl((A-z0)/3)
    if r0<=.5 or K-1-r0+1e-4>=a-.5: v=w=a
    if w>a:
        de=K-1-r0+1e-4; assert de>0 and r0>.5
        for t in (v,w):
            zz=min(.5,A-3*t); assert zz>=.002 and 3*de<2*k-zz-3*t and de<t-zz
    if w<1:
        assert 0<z0<min(a,k-1,m) and z0+1<k
        for c in (lo,hi):
            L=lossf(c); assert 2*z0<2-K+m and z0+K-c+L<2 and L<=c+1e-15
    cost=a+4*(v-a)+((2/3)*math.log((A-3*v)/(A-3*w)) if w>v else 0)+(2*(1-w)/z0 if w<1 else 0)
    return 1-cost/k
k=5/3; mins=[]
for B,m in bands:
    wst=1
    while k<B-1e-12:
        K=min(k+.001,B)
        for i in range(371):
            wst=min(wst,cell(k,K,m,i*.001,(i*.001+.001 if i<370 else m)))
        k=K
    mins.append(wst)
assert min(mins)>.00628; print("exact-products ok",min(mins))
for m,thr in ((.649,.00485),(.647,.00162)):
    w=min(cell(k0,K0,m,i*.001,(i*.001+.001 if i<370 else m),True) for k0,K0 in [(5/3,5/3+.001),(5/3+.001,1.668)] for i in range(371))
    assert w>thr; print("relaxed",m,w)
# adaptive-cutoff exponents m_j/b_j
lows=[5/3]+[B for B,_ in bands[:-1]]
rat=[mm/bl for (B,mm),bl in zip(bands,lows)]
assert abs(max(rat[:1])-.39)<1e-12 and abs(max(rat[:9])-28/65)<1e-12 and abs(max(rat)-196/425)<1e-12
assert .0004*(1+.6*2.17)<.001  # simultaneous quotas
print("adaptive ok")

# ---- #96 spectral endpoints (main table and after the .000044 supplement loss)
for zz,aa,lam0,lam1 in ((.01,1.05,1.104,1.103),(.005,1.62,2.64,2.64),(.001,2.09,4.374,4.372),(.00005,2.20,4.845,4.843)):
    for extra,lam in ((0,lam0),(.000044,lam1)):
        for J in (.09255,.114):
            W=2.2*J+.000679-10.7*zz-extra; M=J+2e-6
            assert (2*aa*W-aa*aa*M)/M>lam
for zz,kk in ((.01,76),(.005,151),(.001,751),(.00005,15001)): assert kk*zz>.75
for zz,kk in ((.005,1501),): assert kk*zz>7.5 and .15*zz*kk>1.125
assert (7/8)*2/((1-.008)*math.factorial(8))<.000044
N=319248
for q,r,mm,l in [(47,157,43,1951),(83,89,43,1607),(47,271,25,823),(71,179,25,1523),(107,271,11,281),(67,431,11,1601),(107,157,19,67),(53,317,19,29)]:
    assert N-l==q*r*mm
assert Fr((N-1951)*(N-281),(N-823)*(N-67))==Fr(473,475)
print("#96 ok")

# ---- #97 budgets and mean-rectangles C(s)
a=.7544
c5=a+6*math.log((2.509-a-.0006)/(2.509-.982-.0006))+4*math.log((2-.982-.0004)/(1-.0004)); assert c5<1.65972
a=.7994; c6=a+4*(.8888-a)+2*math.log(.5/.3888); assert c6<1.66022
for K in (5/3,1.75):
    z=(2-K+.599)/2-.0002; assert a+2*(1-a)/z<.9973*K and z+K-2<(.155 if K<=1.71 else .175)
def C(s):
    m=.509+s/2;a=(1+m)/2-.0001
    return a+6*math.log((2+m-s-a-.0006)/(3*m-.0006))+4*math.log((2*m-.0004)/(1-s-.0004))
assert max(C(i/1000) for i in range(101))<5/3*(1-.0035)
assert .75+6*math.log(7/6)>5/3
print("#97 ok",c5,c6,C(0),C(.1))
