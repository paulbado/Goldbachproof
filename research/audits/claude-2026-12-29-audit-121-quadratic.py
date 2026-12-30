"""Independent numerical checks for the Claude audit of PR #121 commits
ee250c7, 923a208, a09d78d, 4e5b206 (2026-12-29). Plain quadrature (scipy /
midpoint grid), NOT a rigorous certificate: it only checks that the
certified upper bounds of the notes are consistent with the true values.
Runtime: about 2 minutes."""
import math, numpy as np
from scipy import integrate

# --- ee250c7: exponents and the score margin
print("ee250c7 cofactor exponent 2-K-2delta-nu at K=12/7:", 2-12/7-2/200-1/20000)
print("ee250c7 Burgess saving rho (r=25, length P^.27):", .27/25-26/(4*25**2)-.0001)
h=.93
def Jsorted(K,h):
    return integrate.dblquad(lambda u,t:(min(t,h)+min(u,h)-h)/(t*u),.5,K/2,
                             lambda t:t,lambda t:min(1,K-t),epsabs=1e-12)[0]
J=Jsorted(5/3,h); print("J(5/3) =",J," .44*D(5/3)-J =",.44*.212-J)

# --- 923a208: I1, I2, D at K=5/3 and the threshold across [5/3,2]
def W(K,s): return s-1+(max(2/3-s/2,0) if s<=K-.5 else 0)
def logR(s): return math.log(2*s-1) if s<=1.5 else -math.log(s-1)
def I(K,j):
    pts=sorted({p for p in (7/6,4/3,1.5,K-.5) if 1<p<K})
    return integrate.quad(lambda s:W(K,s)**j*logR(s)/s,1,K,points=pts,limit=400)[0]
I1,I2=I(5/3,1),I(5/3,2); D=5/3-1.5-I1
print("923a208: I1=%.9f I2=%.9f D=%.9f D^2-.198 I2=%.3e"%(I1,I2,D,D*D-.198*I2))
for c in (.39,.40):
    print("  min over K in [5/3,2] of D-sqrt(c/2 I2), c=%.2f:"%c,
          min((K-1.5-I(K,1))-math.sqrt(c/2*I(K,2)) for K in np.linspace(5/3,2,300)))

# --- a09d78d: clipped/insured kernel, grouped rounding, U(K,h)
n=2500
x=.5+(np.arange(n)+.5)/(2*n); T,Uu=np.meshgrid(x,x,indexing='ij'); dA=(1/(2*n))**2/(T*Uu)
def Ij(K,h,B):
    s=T+Uu
    w=np.minimum(T,h)+np.minimum(Uu,h)-h+np.where(s<=K-.5,np.maximum(2*h/3-s/2,0),0)
    w=np.minimum(w,1)
    if B: w=np.ceil(B*w-1e-12)/B
    msk=s<=K
    return [0.5*np.sum(w**j*dA*msk) for j in (1,2)]
def U(K,h):
    return 0 if h>=1 else integrate.quad(lambda t:12*(t-h)/(t*(5-K-2*t)),h,1)[0]
cB={0:.60,16:.48,32:.54}
for K,h in ((5/3,.93),(7/4,1.0)):
    for B in (0,16,32):
        a,b=Ij(K,h,B); u=U(K,h); d=K-.5-h-u-a
        print("a09d78d K=%.4f h=%.2f B=%2d: I1=%.6f I2=%.6f U=%.6f D=%.6f margin=%.6f"%(K,h,B,a,b,u,d,d*d-cB[B]/2*b))
print("32-group cap 2.05: 1.05^2 (log 2)^2 =",1.05**2*math.log(2)**2)

# --- 4e5b206: exponents
K=5/3; kap=.1
print("4e5b206 D exponent (K+1)/2-kappa =",(K+1)/2-kap," (37/30 =",37/30,")  saving 2kappa =",2*kap)
