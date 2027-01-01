"""Independent checks for audit claude-2027-01-01-audit-sprint-ht2-terminal-fullfield-omega.
Run: python3 this_file.py (exit 0 = ALL PASS)."""
from fractions import Fraction as Fr
from math import log, exp
from scipy import integrate
import numpy as np
ok=True
def chk(n,c,v=None):
    global ok; ok&=bool(c); print(("PASS " if c else "FAIL ")+n+("" if v is None else f"  [{v}]"))
K=5/3; h=.6671
# HT2 region A/B/C margins (bf1c9ea)
chk("HT2 A both-active", h+.166-K/2<-.00023, h+.166-K/2)
chk("HT2 A only-B", (h-.668)/2<=-.00045+1e-12); chk("HT2 A only-AC", (h-K+1.414-.501)/2<-.0432)
x0=K-1.414-.00001; chk("HT2 tiny x and M3", x0>.25265 and 3*x0>h, x0)
chk("HT2 (V) high-freq saving", max(h/6-x0/2, -.04/6)<=-.0065, max(h/6-x0/2,-.04/6))
chk("HT2 j=3 at u=.535", 2*h-2.5*.535+.002<=-.0013+1e-12)
chk("HT2 j=2 constant", abs((2*h-4/3+.00002+.001)-.0018866667)<1e-6 and 2*h-4/3+.00002+.001-.003<-.00111)
chk("HT2 B t-floor and tail exponent", abs((4-1.39975)/3-.002-.86475)<1e-9 and .00001+2*h-2*.86475+.393<-.0022)
chk("HT2 C margins", (K-1.315-.02)/2-h/6>.0546 and .02+h-1.295/2-.05465<0 and (h-.627)/2-.05465<0)
# D26 mass with A,B (source) and C=2/.0366 (4d321c5): independent midpoint quadrature
def U(s): return min(.535,4/3*(s-1)+.002)
def cap(u,s,cC):
    t=s-u
    if t<.668: return cC
    return 2/.166 if u>=U(s) else 4*t/(.166*.390)
n=1000; us=np.linspace(.501,.647,n+1); ss=np.linspace(1.295,1.414,n+1)
du=us[1]-us[0]; ds=ss[1]-ss[0]
for cC,ub in [(100,.598089270826),(2/.0366,.576650555162)]:
    M=sum(cap(u,s,cC)/(u*(s-u)) for s in (ss[:-1]+ss[1:])/2 for u in (us[:-1]+us[1:])/2)*du*ds
    chk(f"D26 mass C-cap={cC:.3f} below certified upper", M<ub, M)
# D* exponents (4d321c5)
lam=.0366; xa=K-1.407-lam
chk("D* 3(x-a)-h", 3*xa-h>=.0021-1e-12, 3*xa-h)
chk("D* both/h'/6", lam+5*h/6-1.186/2<-.00048); chk("D* both/second", 1.5*lam+7*h/6-5/6<-.00014)
chk("D* only-A second", 2*h/3+(.740-K+lam)/2<-.00029)
# long-factor endpoint (d51e75e)
for Kk in [K,1.68]:
    hh=Kk-1+.00001; A=1-Kk/2-.0002; Bend=1-Kk/2-.005
    chk(f"endpoint E2 active K={Kk:.4f}", 1.5*A+1.5*hh-(Kk+1)/2+(Bend+.002)/2<=-.001775+1e-9)
cap865=4*.865/((1-K/2-.0002)*(2*(.865-(K-1+.00001))-.004)); chk("cap at t=.865 ~52.94", abs(cap865-52.94)<.01, cap865)
# terminal two-root (0214e66) and dimension-two (87ba696)
chk("two-root constant 1/55000", abs(360*5*(1/3000)*.00002/.66-1/55000)<1e-15 and 3*exp(-2*.5772)/.053**2<360 and exp(.5772+1)<5)
T=.99998;U0=9/16
for Km,b1,b2 in [(1.68,.000297,.000481),(1.667,.000246,.000397)]:
    B=8*(1-T)*log((Km-T)/U0)/(1-Km+T)**2; BW=8*(1-T)*((Km-T-U0)+log((Km-T)/U0))/(1-Km+T)**2
    chk(f"dim-two terminal Kmax={Km}", B<b1 and BW<b2, (B,BW))
# full-field adaptive (8d86640)
rho=.9834; mu=2.401
chk("high band margin", rho-1.680001+5/6*.8362>.000232)
Dmax=1.680001-rho+.00002; z=1/3000-.00001-.00002
chk("k<=2305", int(Dmax/(z-.000001))+1<=2305, int(Dmax/(z-.000001))+1)
chk("k<=4 margin", 1.4924-7/8*mu*Dmax>.02888)
chk("k>=6 bracket<=mu", all(mu*(1-1/(2*k))+1/(k-1)<=mu for k in range(6,2400)))
chk("k>=5 margin", 1.680001-(mu*.9+.25)*Dmax-.000021>.00049, 1.680001-(mu*.9+.25)*Dmax-.000021)
# low-balanced direct cap (56de170)
worst=max(-.5-Kk/6+s/3+.6802/2-.000095 for Kk in [K,1.68] for s in np.linspace(1,1.3,31))
chk("low-balanced single-active", worst<-.0044, worst)
chk("low-balanced both-active", abs(1.5*((3-K-1.2)/3-.00021)+.5*K-1.5+1.2/2+1.5e-5+.0003)<1e-9)
# balanced angular integral (36f43cb)
Tt=.6801; hfun=lambda s: log(Tt/(s-Tt))/s
tot=sum(integrate.quad(hfun,a,b)[0]*2/l for a,b,l in [(1.214,1.25,.12),(1.25,1.27,.11),(1.27,1.29,.103),(1.29,1.30,.095)])
chk("balanced pair mass < .2025", tot<.2025, tot)
# omega diffuse (46ca263/56edf1a)
wt=.14/log(41/34); chk("omega designated weight", wt>.7478 and wt<.747817140122, wt)
B2=(K-.5-wt)/(K-.68); chk("omega B2 lower > .4245", B2>.4245, B2)
chk("omega cap with B2<=.31", wt+.31*(K-.68)<1.05369)
print("ALL PASS" if ok else "SOME FAIL"); raise SystemExit(0 if ok else 1)
