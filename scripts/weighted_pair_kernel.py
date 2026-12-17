# Audit of ChatGPT's weighted pair kernel (PR #11 comment, 17 Dec 2026).
# Singles: w(u)=r*u (u<=1/2), w(u)=max(0,1-r(K-u)) (1/2<u<1).  Pairs: c(u,v)=max(1/3, 1-r(K-u-v)-w(u)-w(v)).
# Cost(kappa) = r/2 + int_{1/2}^1 w C du/u + kappa * Jc,  Jc = int_{1/2<u<v<1, u+v<K} c du dv/(uv).
# Closes iff cost < 1.  Sieve-only upper bound at level P^theta has kappa >= 2/theta.
import numpy as np
from scipy.integrate import quad, dblquad
from scipy.optimize import minimize_scalar
def setup(K):
    def lamF(t):
        l1=(6-K-3*t)/6
        return max(1-t, l1 if l1>=1-t else (5-K-2*t)/5)
    def wl(u,r): return max(0.0,1-r*(K-u))
    def singles(r): return r/2+quad(lambda u:wl(u,r)*2/lamF(u)/u,0.5,1,limit=200)[0]
    def Jc(r):
        f=lambda v,u: max(1/3,1-r*(K-u-v)-wl(u,r)-wl(v,r))/(u*v)
        return dblquad(f,0.5,K/2,lambda u:u,lambda u:min(1,K-u),epsabs=1e-10,epsrel=1e-10)[0]
    return singles,Jc
# pointwise check of the certificate on random P-smooth multisets (exact K, items <1)
def check(K,r,trials=200000,seed=1):
    rng=np.random.default_rng(seed); worst=9
    wl=lambda u:max(0.0,1-r*(K-u))
    for _ in range(trials):
        nb=rng.integers(0,4); big=list(rng.uniform(0.5,1,nb))
        if sum(big)>K: continue
        small=K-sum(big)                       # small mass (any split; weight linear r*u)
        tot=r*small+sum(wl(u) for u in big)
        for i in range(nb):
            for j in range(i+1,nb):
                u,v=big[i],big[j]; tot+=max(1/3,1-r*(K-u-v)-wl(u)-wl(v))
        worst=min(worst,tot)
    return worst
for K in [5/3,1.70,1.75,1.80,1.85,1.90,1.95]:
    S,J=setup(K)
    r0=1.3355
    base=(S(r0),J(r0)) if abs(K-5/3)<1e-9 else None
    o=minimize_scalar(lambda r:S(r)+2*J(r),bounds=(1/K,1/(K-1)+0.5),method='bounded',options={'xatol':1e-4})
    r=o.x; s,j=S(r),J(r)
    line=f"K={K:.4f}  r*={r:.4f} singles={s:.4f} Jc={j:.5f} cost@kappa=2: {s+2*j:.4f}  kappa*={(1-s)/j:.3f}  theta needed>{2*j/(1-s):.3f}  min pointwise={check(K,r,40000):.4f}"
    if base: line+=f"\n   [r=1.3355: singles={base[0]:.4f} Jc={base[1]:.8f} kappa*={(1-base[0])/base[1]:.4f} cost@2={base[0]+2*base[1]:.5f}]"
    print(line)
