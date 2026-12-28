"""Independent checks for PR #139 (audit-139). Run: python3 -I claude-2026-12-28-audit-139.py
Part A: exact Fraction certificates (own implementation). Part B: float DHR kappa=2 solve (shooting).
"""
from fractions import Fraction as Q
from math import factorial
import sys, time
RES=[]
def check(name, ok, info=""):
    RES.append(ok); print(("PASS " if ok else "FAIL ")+name+("  "+info if info else "")); sys.stdout.flush()
# ---------- rigorous rational log/exp ----------
def ln_bounds(x, n=24):
    """log x for rational x>0: x=2^j*y, y in [1,2); atanh series, tail bound."""
    x=Q(x); j=0
    while x>=2: x/=2; j+=1
    while x<1: x*=2; j-=1
    def at(y):
        v=(y-1)/(y+1); s=sum(v**(2*i+1)/(2*i+1) for i in range(n))
        return 2*s, 2*s+2*v**(2*n+1)/((2*n+1)*(1-v*v))
    yl,yh=at(x); l2l,l2h=at(Q(2))
    lo=yl+j*(l2l if j>=0 else l2h); hi=yh+j*(l2h if j>=0 else l2l)
    return rd(lo,30),ru(hi,30)
def rd(x,e): x=Q(x)*10**e; return Q(x.numerator//x.denominator,10**e)
def ru(x,e): return -rd(-Q(x),e)
def exp_bounds(x, n=30):
    x=Q(x); assert 0<=x<n
    s=sum(x**k/factorial(k) for k in range(n+1))
    return s, s+x**(n+1)/factorial(n+1)/(1-x/(n+2))
# Euler gamma: H_n-log n-1/(2n) < gamma < same + 1/(12 n^2)
nE=1000; Hn=sum(Q(1,k) for k in range(1,nE+1)); l1000=ln_bounds(nE)
g_lo=Hn-l1000[1]-Q(1,2*nE); g_hi=Hn-l1000[0]-Q(1,2*nE)+Q(1,12*nE*nE)
check("gamma bracket contains 0.57721566490", g_lo<Q(57721566490,10**11)<g_hi, "[%.12f,%.12f]"%(float(g_lo),float(g_hi)))
A_lo=rd(8*exp_bounds(2*g_lo)[0],20); A_hi=ru(8*exp_bounds(2*g_hi)[1],20)
check("A=8e^{2gamma} in (25.35,25.4)", Q(2535,100)<A_lo and A_hi<Q(254,10), "%.8f..%.8f"%(float(A_lo),float(A_hi)))
def I_b(u):  # I(u)=log(u/2)+4/u-2/u^2-3/2, u>=2
    l,h=ln_bounds(Q(u)/2); c=4/Q(u)-2/Q(u)**2-Q(3,2); return l+c,h+c
# ---------- A1: DHR f_2 lower envelope gain (note: root-mesh-negative-singleton, sec. 2) ----------
A0=Q(2535,100)
def LF(u):
    Il=I_b(min(u,Q(4)))[0]; return max(Q(1), A0/(u*u*(1-2*Il)))
gain=Q(0)
for k in range(4267,6400):
    a=Q(k,1000); b=Q(k+1,1000); gain+=(b*b-a*a)*(LF(b-1)-1)
K=Q(4267,1000)**2-gain
check("DHR gain >= 13.1077989865 (logs rounded outward 1e-30)", gain>=Q(131077989865,10**10), "gain=%.12f K=%.12f"%(float(gain),float(K)))
check("K<5.1 hence also <5.2", K<Q(51,10))
# ---------- A2: singleton mass lower 1.2370223273 ----------
low=Q(0)
for k in range(589,1176):
    a=Q(k,10000); b=Q(k+1,10000); s=17*(Q(499,1000)-b); assert s>Q(32,5)
    low+=2*ln_bounds(b/a)[0]*(1-Q(26,5)/s**2)
check("singleton lower >= 1.2370223273", low>=Q(12370223273,10**10), "%.12f"%float(low))
# ---------- A3: Chernoff population upper ----------
t=Q(27,20); s=17*Q(499,2000)
ser=2*sum(t**k/(k*factorial(k)) for k in range(1,30)); tail=2*t**30/(30*factorial(30))/(1-t/31)
expo=ser+tail-t*s
e74=exp_bounds(Q(7,4))[0]
check("Chernoff exponent < -7/4", expo<-Q(7,4), "exponent<=%.9f"%float(expo))
check("e^{-7/4}<0.174", 1/e74<Q(174,1000))
upper=1/(1-Q(174,1000))
check("population upper 1/(1-.174)=1.2106537530", abs(upper-Q(12106537530,10**10))<Q(1,10**10), "%.13f"%float(upper))
check("gap singleton-lower minus population-upper > .02", low-upper>Q(2,100), "gap=%.10f"%float(low-upper))
# ---------- A4: seven-factor (joint-seven-factor-population) ----------
xi=Q(41,100); tau=8-2/xi
check("tau=8-2/xi=128/41", tau==Q(128,41), "%.10f"%float(tau))
P0=1-Q(51,10)/(17*Q(499,1000))**2
check("P_0=1-5.1/8.483^2 > .92912856", P0>Q(92912856,10**8), "%.12f"%float(P0))
# Sigma lower (5) on grid 1/1000, own implementation: J by left numerator/I, right denominator
Jacc={4000:Q(0)}; acc=Q(0)
for k in range(4000,7000):
    a=Q(k,1000); b=Q(k+1,1000)
    acc+=Q(1,1000)*(a-2)**2*max(Q(0),I_b(min(a-2,Q(4)))[0])/b**3; acc=rd(acc,20); Jacc[k+1]=acc
sig={}
for k in range(1000,7001):
    u=Q(k,1000); Ih=I_b(u)[1] if u>2 else Q(0)
    sig[k]=rd(u*u/A_hi*(1-2*Ih+4*Jacc.get(k,Q(0))),20)
for k in range(1001,7001): sig[k]=max(sig[k],sig[k-1])
check("Sigma lower bound positive on [1,7]", min(sig.values())>0)
U0=Q(0)
for k in range(588,4100):
    a=Q(k,10000); b=Q(k+1,10000); sk=17*(Q(499,1000)-b)
    kk=min(7000,(sk*1000).numerator//(sk*1000).denominator)
    U0+=ru(2*ln_bounds(b/a)[1]*(1-a/xi)/sig[kk],18)
check("U_0 (outward-rounded 1e-18) <= 2.891196117183", U0<=Q(2891196117183,10**12), "U0=%.12f"%float(U0))
marg=tau*P0-U0
check("margin tau*P0-U0 > .0094979", marg>Q(94979,10**7), "margin=%.10f ratio=%.10f (relative margin %.4f%% of U0)"%(float(marg),float(marg/tau),float(100*marg/U0)))
# ---------- Part B: numeric DHR kappa=2 functions ----------
import numpy as np
from scipy.optimize import brentq
gam=0.5772156649015329; A=8*np.exp(2*gam)
h=2.5e-4; S=24.0; n=int(round(S/h)); tt=np.arange(n+1)*h; k2=int(round(2/h)); k1=int(round(1/h))
R=np.ones(n+1)
for i in range(k2,n):
    R[i+1]=R[i]-h*((tt[i]-2)**2*R[i-k2]/tt[i]**3+(tt[i+1]-2)**2*R[i+1-k2]/tt[i+1]**3)
sigma=lambda s: np.interp(s,tt,tt**2*R/A)
def solve(al,be):
    F=np.empty(n+1); F[0]=np.inf; F[1:]=A/(tt[1:]**2*R[1:]); f=np.zeros(n+1)
    ia=int(round(al/h)); ib=int(round(be/h)); If=0.0; IF=tt[ia]**2*F[ia]
    for i in range(ib,n):
        If+=h*(tt[i]*F[i-k1]+tt[i+1]*F[i+1-k1]); f[i+1]=If/tt[i+1]**2
        if i>=ia:
            IF+=h*(tt[i]*f[i-k1]+tt[i+1]*f[i+1-k1]); F[i+1]=IF/tt[i+1]**2
    return F,f
alof=lambda be: brentq(lambda a: solve(a,be)[0][-1]-1,5.2,5.6,xtol=1e-7)
be=brentq(lambda b:(lambda F,f:(F-f)[-1])(*solve(alof(b),b)),4.262,4.27,xtol=1e-6); al=alof(be)
F,f=solve(al,be); Fs=lambda s: np.interp(s,tt,F); fs=lambda s: np.interp(s,tt,f)
check("beta_2 ~ 4.2664 (Franze table 4.266), alpha_2 ~ 5.3577", abs(be-4.2664)<2e-3 and 5.32<al<5.40, "beta=%.4f alpha=%.4f"%(be,al))
ss=np.arange(6.4,24,0.005)
check("f_2(s) >= 1-5.2/s^2 numerically on [6.4,24]", np.all(fs(ss)>=1-5.2/ss**2), "min s^2(1-f_2)=... max=%.4f (vs 5.2)"%max(ss**2*(1-fs(ss))))
check("f_2(4.35)>0 (four-mark note)", fs(4.35)>0, "f2(4.35)=%.4f f2(4.386)=%.4f"%(fs(4.35),fs(4.386)))
# true-function versions
lowT=sum(2*np.log((k+1)/k)*fs(17*(.499-(k+1)/1e4)) for k in range(589,1176))
popS=1/sigma(17*.499); popF=Fs(17*.499)
check("singleton gap with true f_2 / Selberg 1/sigma_2", lowT-popS>0.02, "lower=%.4f, 1/sigma2(8.483)=%.5f, F2(8.483)=%.5f, gap=%.4f"%(lowT,popS,popF,lowT-popS))
U0T=sum(2*np.log((k+1)/k)*(1-(k/1e4)/.41)/sigma(17*(.499-(k+1)/1e4)) for k in range(588,4100))
check("seven-factor with true sigma_2, f_2", .41*0+ (8-2/.41)*fs(8.483)-U0T>0, "U0_true=%.6f tau*f2=%.6f margin=%.5f"%(U0T,(8-2/.41)*fs(8.483),(8-2/.41)*fs(8.483)-U0T))
# Ω<=6 test at xi=.41 (threshold 7-2/xi)
check("six-factor analogue fails (expected)", (7-2/.41)*fs(8.483)-U0T<0, "%.4f"%((7-2/.41)*fs(8.483)-U0T))
# dhr-joint-band table with true F_2 (float, coarse T=20000)
T=20000; d=.49999
for v,xv,c in [(14,.3935,.008),(15,.404,.063),(17,.42,.113),(19,.432,.123)]:
    Y=int(round(T*xv)); i=np.arange(T//v,Y)
    U=np.sum(2*(Y-i)/(Y*i)*Fs(v*(d-(i+1)/T))); P=fs(v*d); ta=8-2/xv
    check("joint-band v=%d coefficient > %.3f"%(v,c),(ta*P-U)/ta>c,"P=%.5f U=%.5f coef=%.5f"%(P,U,(ta*P-U)/ta))
pc=sum(2*np.log(1+1/i)*np.log(1+1/j)*Fs(17*(d-(i+j+2)/100)) for i,j in [(8,15),(9,14),(10,12)])
check("three pair costs < .0748",pc<.0748,"%.5f"%pc)
print("SUMMARY", "ALL PASS" if all(RES) else "SOME FAIL", sum(RES),"/",len(RES))
