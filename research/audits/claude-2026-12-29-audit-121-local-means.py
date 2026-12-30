import numpy as np
from scipy import integrate
h=.93; th=39/50; al=13/30
def w(t,u): return min(t,h)+min(u,h)-h
def J(K):
    f=lambda u,t: w(t,u)/(t*u)
    r,_=integrate.dblquad(lambda u,t: w(t,u)/(t*u), .5, K/2, lambda t:t, lambda t:min(1,K-t),epsabs=1e-12,epsrel=1e-12)
    return r
def Mloc(K):
    g=th*K; d=(1-th)*K
    def F(t,u):
        if t+u<=g or al*u>=d: return 1
        return 2*u/(u-d)
    # split integration at lines for accuracy: integrate in u inner with breakpoints
    def inner(t):
        lo,hi=t,min(1,K-t)
        if hi<=lo: return 0
        pts=sorted(set([lo,hi]+[x for x in (g-t,d/al) if lo<x<hi]))
        s=0
        for a,b in zip(pts,pts[1:]):
            s+=integrate.quad(lambda u: w(t,u)*F(t,u)/(t*u),a,b,epsabs=1e-13,epsrel=1e-13,limit=200)[0]
        return s
    tp=sorted(set([.5,K/2]+[x for x in (g-1,g/2,K-1,K-d/al,g-d/al,h) if .5<x<K/2]))
    return sum(integrate.quad(inner,a,b,epsabs=1e-12,epsrel=1e-12,limit=200)[0] for a,b in zip(tp,tp[1:]))
def U(K): return integrate.quad(lambda t:12*(t-h)/(t*(5-K-2*t)),h,1,epsabs=1e-14)[0]
def T3(K):
    return integrate.tplquad(lambda z,u,t:(2*h-t-u-z)/(t*u*z), .5, K/3, lambda t:t, lambda t:(K-t)/2, lambda t,u:u, lambda t,u:min(1,K-t-u),epsabs=1e-12,epsrel=1e-10)[0]
def A(K): return K-.5-h-U(K)-4/(2-K)*T3(K)
D=lambda K:.212+.8*(K-5/3)
for K in np.linspace(5/3,12/7,6):
    m=Mloc(K); j=J(K); a=A(K)
    print(f"K={K:.5f} J={j:.9f} Mloc={m:.9f} D={D(K):.6f} .93D-.00192={.93*D(K)-.00192:.6f} Mloc/D={m/D(K):.5f} J/D={j/D(K):.5f} A={a:.9f} A-D={a-D(K):.6f}")
