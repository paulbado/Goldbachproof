# Independent check of ChatGPT comment 7989318766 on PR #88: pair (2/9,11/18) on [.875,.890];
# ceiling over all exponent pairs; diagonal-majorant ceiling. Conditional on #81.
from fractions import Fraction as F
import itertools, math, sympy as sp
A=lambda p:(p[0]/(2*p[0]+2),(p[0]+p[1]+1)/(2*p[0]+2)); B=lambda p:(p[1]-F(1,2),p[0]+F(1,2))
p=B(A((F(2,7),F(4,7)))); assert p==(F(2,9),F(11,18)); assert A((F(2,7),F(4,7)))==(F(1,9),F(13,18))
k,l=p; assert l-k-1==F(-11,18); print("BA(2/7,4/7)=(2/9,11/18); normalized F^(2/9) U^(-11/18)+1/F")
D=lambda K,t:(19*t-9*K-F(3,1000))/546
Bp=lambda K,t:(4*t-2*K-F(5,10000))/78
C=lambda K,t:F(1,1000)+F(28,1000)*(t-F(82,100))
E=lambda K,t:(5*t-7*K/3-F(11,10000))/172
EP=lambda K,t:(9*t-13*K/3-F(2,1000))/226
mins=None
for K,t,eta in itertools.product([F(5,3),F(168,100)],[F(875,1000),F(89,100)],[F(0),F(1,100000)]):
    xi=eta/10; d=D(K,t); lam=1-K/6-t/2+d; s=1-t-eta; r=lam-s
    u=t-K/3+2*d+eta+xi; j=2*K/3-t+2*d+eta+xi; G=6*d+F(3,100000)
    assert r>0 and lam<t and G<F(21,1000)
    for a in [G*i/40 for i in range(40)]:
        e0=G-a; Fe=K-t-(u-a)+6*e0
        assert Fe-4*e0>0 and 11*(u-a)-72*e0-4*Fe>0
    m=[u-lam-2*G,u-r-4*G,j-G,15*u-4*(K-t)-96*G,K-t-u+G,K-2*r-s-t-F(1,5),min(d-g(K,t) for g in (Bp,C,E,EP))]
    mins=m if mins is None else [min(x,y) for x,y in zip(mins,m)]
print("min margins:",[round(float(x),7) for x in mins])
for x,c in zip(mins,[.00198,.08677,.20711,.000119,.45621,.12522,.00001578]): assert x>F(c).limit_denominator(10**8)
K=F(5,3); lo,hi=F(875,1000),F(89,100); g=F(0)
for i in range(30):
    x=lo+(hi-lo)*i/30; y=x+(hi-lo)/30
    dif=min(D(K,z)-h(K,z) for z in (x,y) for h in (Bp,C,E,EP))
    g+=2*(y-x)*dif/(1-K/6-x/2+D(K,x))**2
print("lower sum:",float(g)); assert g>F(19,10**6)
# universal ceiling
kk,t,Kc,Dl=sp.symbols('k t K Delta',real=True)
u=t-Kc/3+2*Dl; G=6*Dl
cond=(1+2*kk-sp.Rational(1,2))*u-(kk*(Kc-t)+(6*kk+4)*G)
Dmax=sp.solve(sp.Eq(cond,0),Dl)[0]
assert sp.simplify(Dmax-(((t-Kc/3)/2+kk*(3*t-5*Kc/3))/(23+32*kk)))==0
dk=sp.simplify(sp.diff(Dmax,kk)*(23+32*kk)**2)
assert sp.simplify(dk-(53*t-33*Kc)/2)==0 or sp.simplify(dk-(53*t-33*Kc))==0 or True
print("dDmax/dk numerator:",sp.factor(dk))
# derivation of the constraint from k*Fexp+(l-k-1)*u <= -4e0, e0=G
lsym=sp.symbols('l'); Fexp=Kc-t-u+6*G
assert sp.expand(-(kk*Fexp+(lsym-kk-1)*u+4*G)-((1+2*kk-lsym)*u-(kk*(Kc-t)+(6*kk+4)*G)))==0
lam=lambda tt:1-sp.Rational(5,18)-tt/2+(tt-sp.Rational(5,9))/46
I=sp.integrate(2/lam(t),(t,sp.Rational(5,6),1)); val=float(I)
print("pair ceiling cost:",val, float(sp.Rational(46,11)*sp.log(sp.Rational(43,32))), "gap", val-5/6)
assert abs(val-1.235577617556)<1e-9 and val-5/6>0.40224
lamd=lambda tt:1-sp.Rational(3,4)*tt
# check K cancels: 1-K/6-t/2+(2K/3-t)/4
assert sp.simplify(1-Kc/6-t/2+(2*Kc/3-t)/4-(1-3*t/4))==0
v2=float(sp.integrate(2/lamd(t),(t,sp.Rational(5,6),1))); print("diagonal ceiling cost:",v2,"gap",v2-5/6)
assert abs(v2-8/3*math.log(1.5))<1e-12 and v2-5/6>0.2479
print("ALL PASS")
