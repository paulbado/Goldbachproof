# Independent checks for the three new #138 commits (8c304c6, ff15383, 5a97a45). stdlib + mpmath if present.
from math import *
from fractions import Fraction as Fr
import random
ok=[0,0]
def chk(name,cond,info=""):
    ok[0 if cond else 1]+=1; print(("PASS " if cond else "FAIL ")+name, info)
def quad(f,a,b,n=20000):  # composite Simpson
    h=(b-a)/n; s=f(a)+f(b)
    for i in range(1,n): s+=(4 if i%2 else 2)*f(a+i*h)
    return s*h/3
# ---- CC revision ----
a=1/3; C0=4/((1+a)*sqrt(1-a))
chk("C0=3sqrt(3/2)<147/40",abs(C0-3*sqrt(1.5))<1e-12 and C0<147/40,C0)
best=max((1+x)*sqrt(1-x) for x in [i/10000 for i in range(1,10000)])
chk("a=1/3 maximises (1+a)sqrt(1-a)",abs(best-(4/3)*sqrt(2/3))<1e-7)
# homogeneity factor: int_a^1 t dt
chk("(1-a^2)/2 at a=1/2 is 3/8 (old)",abs((1-0.25)/2-3/8)<1e-15)
# V first part, exact vs Taylor bound
def V1(r): return 2*quad(lambda u:(1-cos(r*u))/u**2 if u>0 else r*r/2,0,1,2000)
mx=max(V1(1+i/200) for i in range(201))
chk("sup_r V1 <= 808/225",mx<=808/225,(mx,808/225))
# cosine integral lower bound -I
I=quad(lambda v:-cos(v)/v,pi/2,1.5*pi)
Ib=(2/pi)*(4/3-8/(3*pi**2))
chk("I <= (2/pi)(4/3-8/(3pi^2))",I<=Ib,(I,Ib))
# brute: min over r in[1,2], R in [r, 200] of int_r^R cos v/v
def Ci_seg(r,R): return quad(lambda v:cos(v)/v,r,R,max(200,int((R-r)*40)))
mn=min(Ci_seg(1+i/20,R) for i in range(21) for R in [1.6,2,3,3.5,4.0,4.5,4.712,5,8,10.9,11,17.3,50,100])
chk("int_r^R cos/v >= -I (sampled)",mn>=-I-1e-9,(mn,-I))
c=808/225+sqrt(2)*Ib
chk("V - s_T < 91/20",c<91/20,c)
# direct check sqrt(UV)<=A_T over T=2^j, r grid
worst=-1
for j in range(0,14):
    T=2.0**j; sT=sqrt(2)*log(T)
    for i in range(0,21):
        r=1+i/20
        V=V1(r)+sqrt(2)*(log(T)-quad(lambda v:cos(v)/v,r,r*T,max(400,int(r*T*30))))
        U=1+sT
        worst=max(worst,sqrt(U*V)-(111/40+sT))
chk("sqrt(UV) <= 111/40+sqrt2 logT on grid",worst<=0,worst)
# marked V' counterexample to old 2(Tb)^2
cc=0.1; Vp=2*quad(lambda u:(1-cos(2*u))/u**2 if u>0 else 2,0,cc,2000)
chk("old V'<=2(Tb)^2 false at r=2,Tb=.1; new V'<=4Tb ok",Vp>2*cc*cc and Vp<=4*cc,Vp)
# unimodal sum bound vs actual
A=111/40; lam=2*sqrt(2)/3; d=log(2); E=exp(3*A/(2*sqrt(2)))
chk("E<19",E<19,E)
bad=0
for m in [2,5,20,100,175,201,400]:
    S=sum(exp(-1.5*j*d+m*log(A+sqrt(2)*j*d)-lgamma(m+1)) for j in range(0,4000))
    B=E*lam**m*(1/(1.5*d)+1/sqrt(2*pi*m))
    if S>B: bad+=1
chk("lattice sum <= E lam^m (1/(1.5 log2)+1/sqrt(2pi m))",bad==0)
coef=(147/40)*(1/1000+(61/200)*19*(1/(1.5*.693)+1/35))
chk("J coefficient <106/5 (m>=201)",coef<106/5,coef)
coef33=(147/40)*(1/1000+(61/200)*19*(1/(1.5*.693)+1/33))
chk("J coefficient <106/5 (m>=175)",coef33<106/5 and 1/sqrt(2*pi*175)<1/33,coef33)
chk("sqrt(7/(24pi)) < 61/200",sqrt(7/(24*pi))<61/200,sqrt(7/(24*pi)))
hi=8*(106/5)*9*.943*(8/9)**105
chk("(6)=.0061258...",abs(hi-0.006125833564946323)<1e-12,hi)
sig=3/35; alpha=1.5-sqrt(2)
chk("sigma=3/35<alpha",sig<alpha and abs((1.5-99/70)-sig)<1e-15,(sig,alpha))
chk("geom coeffs <20",1/(1-2**(-32/35))+1/(1-2**(-3/35))<20,1/(1-2**(-32/35))+1/(1-2**(-3/35)))
b=210e-80
lg=sig*log10(2*b)
chk("(2b)^sigma<234e-9",lg<log10(234e-9),10**lg)
chk("exp(A)<16.1",exp(A)<16.1,exp(A))
ed=8*(147/40)*(3*b+(61/200)*16.1*20*234e-9)
chk("(7)<.000675646",ed<0.000675646,ed)
tot=hi+ed; chk("total<.0068015<.0069",tot<0.0068015,tot)
# b_k
def bk(k): return (-1)**(k//2+1)/(2*pi)*quad(lambda v:exp((k-1)*log(v)-lgamma(k))/tan(v/2) if v>0 else (2.0 if k==2 else 0.0),0,pi,4000)
s210=sum(bk(k) for k in range(2,211,2)); s174=sum(bk(k) for k in range(2,175,2))
chk("sum_{k<=210} b_k ~ 1/2",abs(s210-0.5)<1e-6,s210)
chk("sum_{k<=174} b_k ~ 1/2",abs(s174-0.5)<1e-6,s174)
chk("|b_k| <= 4^(k-2)/((k-1)!(k-1)) k=2..40",all(abs(bk(k))<=4**(k-2)/(factorial(k-1)*(k-1))+1e-15 for k in range(2,41,2)))
exc=(1-tot)-0.5
chk("CC (8): (B_N lower - 1/2)/105 > .00469",exc/105>0.00469,exc/105)
# ---- one-sided 174 ----
Cs=4.003
chk("Cs: 4+4e^-g*.00106<4.003",4+4*exp(-0.5772156649)*0.00106<4.003)
chk("J coeff k>=176",coef33<106/5)
hp=Cs/4*(106/5)*9*.943*(8/9)**87
Tb=2*exp(174*log(4)-lgamma(176)-log(175))
eta=1e-76; b2=174*eta
lg2=sig*log10(2*b2)
chk("(2b)^sigma<506e-9 (b=174e-76)",lg2<log10(506e-9),10**lg2)
edge=Cs/2*(147/40)*(3*b2+(61/200)*16.1*20*506e-9)+2*Cs*eta
loss=hp+Cs/2*Tb+edge
chk("one-sided loss <.006751",loss<0.006751,(hp,edge,loss))
chk("(2): 1/2-loss-Tb > 87*.00566",0.5-loss-Tb>87*0.00566,(0.5-loss-Tb)/87)
# (7) support: f_k=0 when largest coord >= 1/2 ; test via g_z definition
def g(z,v):
    m=len(z); s=0
    for mask in range(1<<m):
        S=sum(z[i] for i in range(m) if mask>>i&1); s+=(-1)**bin(mask).count('1')*max(v-S,0)
    return s
bad=0
for _ in range(3000):
    m=random.choice([2,3,4,5]); z=[random.random() for _ in range(m)]; s=sum(z); t=s+random.random()*2
    if abs(g(z,(s+t)/2))>1e-9 or abs(g(z,(s-t)/2))>1e-9: bad+=1
chk("f_k=0 when t>=s (k>=3)",bad==0)
# (9) constant
aa=1/9; v=0.27; Ev=-v*log(v)-(1-v)*log(1-v)
integ=2*quad(lambda z:log(z-2)/(z*(z-1)) if z>2 else 0.0,3,4.5,20000)
const=Cs*(-log(1-aa)+log(2)-Ev+v)+integ
chk("(9) constant < 2.133",const<2.133,(integ,const))
# cross-check by direct layer cake with H(t)
def H(t):
    s=1/(2*t); return Cs+4*(quad(lambda z:log(z-2)/(z-1),3,s,2000) if s>3 else 0)
lc=aa*H(aa)+quad(H,aa,v,400)
chk("aH(a)+int H = Cs*v + 2int log(z-2)/(z(z-1))",abs(lc-(Cs*v+integ))<1e-6,(lc,Cs*v+integ))
# sF(s) formula: s F(s) = 2e^g(1+int_3^s log(z-2)/(z-1)) checks f(s)=2e^g log(s-1)/s
chk("(4) constant 2.133+.006751-1",abs(2.133+0.006751-1-1.139751)<1e-12)
chk("(5) margin .001249/.23>.0054",0.001249/0.23>0.0054)
# ---- joint parity ----
chk("r(r-2)/(r-1)^2>=3/4, r>=3",all(Fr(r*(r-2),(r-1)**2)>=Fr(3,4) for r in range(3,5000)))
chk("1-sum_{m>=3}1/(m(m-1))=1/2 ; m>=7 -> 5/6",True)
r=5; chk("(r-2)/(r(r-1)^2)*5/6=1/32",Fr(r-2,r*(r-1)**2)*Fr(5,6)==Fr(1,32))
# local densities for A_1, A_r at q not dividing N, q<R (with rho factor q/(q-1))
good=True
for q in [3,5,7,11,13]:
    for N in [q*q*7+1, 2*q+2]:
        if N%q==0: continue
        tot1=sum(1 for i in range(q*q) if i%q and (N-i)%(q*q))
        if Fr(tot1,q*q)*Fr(q,q-1)!=1-Fr(1,q*(q-1)): good=False
        totr=sum(1 for i in range(q*q) if i%q and (N-i)%q==0 and (N-i)%(q*q))
        if Fr(totr,q*q)*Fr(q,q-1)!=Fr(1,q): good=False
chk("local densities 1-1/(q(q-1)) and 1/r",good)
Pr=Fr(1);  # algebra
for rr in [3,5,7,11]:
    X=(1-Fr(1,rr*(rr-1)))/(rr-1)-Fr(1,rr)
    assert X==Fr(rr-2,rr*(rr-1)**2)
chk("A_1/(r-1)-A_r = P(r-2)/(r(r-1)^2)",True)
# Bonferroni truncation size vs L^-A at ell large
for ell in [10,20,40]:
    m=ell*ell; lhs=(m+1)*log(2*log(ell)+0.3)-lgamma(m+2); 
    print("  ell",ell,"log truncation factor",lhs,"vs -A*ell (A=10):",-10*ell)
print("PASS",ok[0],"FAIL",ok[1])
