# Joint (r, pair kernel, singles profile) budget at K=5/3 -- audit of ChatGPT's r=3/4 proposal (PR #13 comment 7797552761).
# Singles w(u)=r*u (u<=1/2), w(u)=max(0,1-r(K-u)) (1/2<u<1); small part costs r/2 (truth).
# Pair kernel: c(u,v)=max(floor, 1-r(K-u-v)-w(u)-w(v)), floor = the least uniform value making every triple feasible.
# cost = r/2 + int_{1/2}^1 w(u) C(u) du/u + kappa * int c du dv/(uv) over 1/2<u<v<1, u+v<K.
import numpy as np, math
from scipy.integrate import quad, dblquad
from scipy.optimize import minimize_scalar
K=5/3
def lamF(t):
    l1=(6-K-3*t)/6
    return max(1-t, l1 if l1>=1-t else (5-K-2*t)/5)
CF=lambda u:2/lamF(u); C2=lambda u:2.0
def wl(u,r): return max(0.0,1-r*(K-u))
def floor(r,n=60):
    g=np.linspace(0.5,K-1,n); best=9
    for a in g:
        for b in g:
            for c in g:
                s=a+b+c
                if s<=K+1e-12: best=min(best,r*(K-s)+wl(a,r)+wl(b,r)+wl(c,r))
    return max(0.0,(1-best)/3)
def singles(r,C): return r/2+quad(lambda u:wl(u,r)*C(u)/u,0.5,1,limit=200)[0]
def Jc(r,fl):
    f=lambda v,u:max(fl,1-r*(K-u-v)-wl(u,r)-wl(v,r),0.0)/(u*v)
    return dblquad(f,0.5,K/2,lambda u:u,lambda u:min(1,K-u),epsabs=1e-10,epsrel=1e-10)[0]
J0=dblquad(lambda v,u:1/(u*v),0.5,K/2,lambda u:u,lambda u:min(1,K-u))[0]
print(f"J0 = {J0:.10f};  int_(1/2)^1 w/u at r=3/4 = {3/8-math.log(2)/4:.10f}")
r=0.75; fl=floor(r)
print(f"r=3/4: n=2 deficit 1/4 constant; least triple floor = {fl:.4f} (so c = 1/4 suffices, not 1/3)")
for cc in [1/3,1/4]:
    Bmax=1-3/8-3*cc*J0
    print(f"  c={cc:.4f}, pair kappa=3: need B < {Bmax:.6f}, weighted mean singles multiplier < {Bmax/(3/8-math.log(2)/4):.4f};"
          f" uniform C=2 cost = {3/8+2*(3/8-math.log(2)/4)+3*cc*J0:.6f}")
print(f"  F profile at r=3/4: singles S = {singles(r,CF):.4f}  (B = {singles(r,CF)-3/8:.4f}, mean multiplier {(singles(r,CF)-3/8)/(3/8-math.log(2)/4):.3f})")
# joint optimum over r: best kappa* with the F profile, and with C=2
for name,C in [("F",CF),("C=2",C2)]:
    def neg(r):
        fl=floor(r,30); return -(1-singles(r,C))/Jc(r,fl)
    o=minimize_scalar(neg,bounds=(1/K+1e-3,1.6),method='bounded',options={'xatol':1e-3})
    print(f"  profile {name}: best r = {o.x:.4f}, max kappa* = {-o.fun:.4f}  (sieve level needed {2/(-o.fun):.4f})")
# tradeoff: for pair kappa in {2,2.27,3,4}, the best (over r) allowed weighted mean singles multiplier
for kap in [2.0,2.27,3.0,4.0]:
    def neg(r):
        fl=floor(r,30); I=quad(lambda u:wl(u,r)/u,0.5,1)[0]
        return -((1-r/2-kap*Jc(r,fl))/I if I>0 else -9)
    o=minimize_scalar(neg,bounds=(0.62,1.6),method='bounded',options={'xatol':1e-3})
    print(f"  pair kappa={kap}: best r={o.x:.4f}, allowed weighted-mean singles multiplier < {-o.fun:.4f}")
