"""Independent float check (scipy quadrature + optimisation) of the four #121 short-frontier notes.

Method differs from the authors' verifiers:
  * every capacity (U_b BT, U_I Iwaniec, H++ tail H_K(z), cofactor integral of G) is computed by
    adaptive quadrature of the raw density, not by the closed forms;
  * the c-maximisation in the short/triple frontiers is done exactly (scalar bounded optimiser),
    not by a tangent;
  * parameters are re-optimised from scratch at fixed K (no cells), so my value should be
    >= the certified cell minimum (cells lose a little).
"""
import math
from scipy.integrate import quad
from scipy.optimize import minimize, minimize_scalar, brentq

def U_bt(b):  return quad(lambda t: 2*(b-t)/(t*(1-t)), .5, b, epsabs=1e-14, epsrel=1e-13)[0]
def U_iw(a):  return quad(lambda t: 8*(a-t)/(t*(6-7*t)), .5, a, epsabs=1e-14, epsrel=1e-13)[0]
def H_pp(K,z):return quad(lambda t: (t-z)*12/(t*(5-K-2*t)), z, 1, epsabs=1e-14, epsrel=1e-13)[0]
def G(c):     return c/2-1+math.exp(-c/2)

# closed forms quoted in the notes, for comparison
def U_bt_cf(b): return 2*(b*math.log(2*b)+(1-b)*math.log(2*(1-b)))
def U_iw_cf(a): return 8*((a/6)*math.log(2*a)+(1/7-a/6)*math.log((6-7*a)/2.5))
def H_cf(K,z):
    C=5-K; return 12*((z/C)*math.log(z)+(1-2*z/C)/2*math.log((C-2*z)/(C-2)))

print("closed form vs quadrature")
for b in (.59,.618,.6266976,.65):
    print(f"  U_bt({b}) quad {U_bt(b):.15f} cf {U_bt_cf(b):.15f}")
for a in (.59413,.6266976,.6666):
    print(f"  U_iw({a}) quad {U_iw(a):.15f} cf {U_iw_cf(a):.15f}")
for K,z in ((5/3,.9372),(1.67,.95),(5/3,.9241)):
    print(f"  H({K:.4f},{z}) quad {H_pp(K,z):.15f} cf {H_cf(K,z):.15f}")
# bathtub identity G(c) = c*z_c - int_0^{z_c} (z_c-w) 2/(.5-w) dw  ... via layer cake
for c in (.1,.2,.213,.25):
    zc=(1-math.exp(-c/2))/2
    lc=quad(lambda z: c+2*math.log(1-2*z), 0, zc)[0]
    print(f"  bathtub c={c}: layer-cake {lc:.15f}  G(c) {G(c):.15f}")

# ---------- note 1: triple / short complement (7fcafe8) ----------
print("\n[7fcafe8] triple/short complement")
def ccap(b,K,U):
    f=lambda c:(3*b-K)*c+G(c)-U
    return brentq(f,0,1) if f(1)>0 else 1.0
K0=5/3
print("  c cap at b=.59, K=5/3:", ccap(.59,K0,U_bt(.59)), " BT-only U/(3b-K):", U_bt(.59)/(3*.59-K0))
print("  c cap at b=.59, K=5/3+1e-4:", ccap(.59,K0+1e-4,U_bt(.59)))
r=minimize_scalar(lambda b: ccap(b,K0,U_bt(b)), bounds=(.56,.75), method='bounded')
print(f"  best BT triple cap over b at K=5/3: c<{r.fun:.6f} (b={r.x:.5f})")
Kn=K0+1e-4
print("  D_low bound at c=.2, K=5/3+1e-4:", (U_bt(.59)-(3*.59-Kn)*.2-G(.2))/.08)
def max_over_c(Cc,coefG):
    r=minimize_scalar(lambda c: -(Cc*c-coefG*G(c)), bounds=(0,1), method='bounded')
    return max(-r.fun, 0.0, Cc*1-coefG*G(1))
def triple_gap(K,b,s0):
    r=(s0-1)/(2*b-s0)
    return K-1.5-(r*U_bt(b)+max_over_c(K-1-r*(3*b-K),1+r))
for K in (K0,1.67):
    s0=K-.5+.001
    rr=minimize_scalar(lambda b:-triple_gap(K,b,s0), bounds=(.59,.75), method='bounded')
    print(f"  excess lower bound, K={K:.5f}, s0=K-.499: {-rr.fun:.6f} (b={rr.x:.5f})")
rr=minimize_scalar(lambda b:-triple_gap(K0,b,1.17), bounds=(.59,.75), method='bounded')
print(f"  excess lower bound K=5/3, s0=1.17: {-rr.fun:.6f} (b={rr.x:.5f})")

# ---------- note 2: short frontier (14442d6) ----------
print("\n[14442d6] coupled short frontier (H++ singleton deficit)")
ks=11/200
def short_bound(K,kap,b,a0):
    s0=K-.5+kap; d=s0-1; al=2*ks*a0
    if not (0<d and s0<2*b and K<3*b and b<1 and 0<=a0<=1): return -1
    R=(d+al)/(2*b-s0); C=K-1+al-R*(3*b-K)
    up=R*U_bt(b)+max_over_c(C,1+R)-al+ks*a0*a0
    return (K-1.5-up)/(1+al/d)
claims2={.001:.0162,.005:.0136,.01:.0099,.015:.0058,.02:.0013}
for kap,cl in claims2.items():
    vals=[]
    for K in (K0,1.67):
        res=minimize(lambda p:-short_bound(K,kap,p[0],p[1]), [.627,.47], method='Nelder-Mead',
                     options={'xatol':1e-9,'fatol':1e-13,'maxiter':4000})
        vals.append(-res.fun)
    print(f"  kappa={kap}: X lower at K=5/3 {vals[0]:.6f}, at K=1.67 {vals[1]:.6f}; certified {cl}")

# ---------- notes 3/4: shared cofactor envelope with BT or Iwaniec angular cap ----------
def Gint(K,b,z,mu,beta,kind):
    def g(w):
        g3=(1+beta)*(K-w)-z-3*beta*b
        g2=(K-w-z-mu) if kind=='count' else (1-mu)*(K-w)-z
        return max(0.0,g3,g2)
    # support
    a1,d1=(1+beta)*K-z-3*beta*b,1+beta
    a2,d2=(K-z-mu,1.0) if kind=='count' else ((1-mu)*K-z,1-mu)
    wmax=max(0,a1/d1,a2/d2)
    if wmax>=.08: return None
    pts=[0,wmax]+[p for p in ((a1-a2)/(d1-d2),) if 0<p<wmax]
    return quad(lambda w: g(w)*2/(.5-w), 0, wmax, points=pts[2:] or None, epsabs=1e-14, epsrel=1e-12)[0], wmax
def shared_bound(K,kap,b,z,mu,kind,Ufun):
    s0=K-.5+kap
    if not(.5<b<z<1 and z>=.8 and s0>z and 2*b>s0 and 3*b>K and 0<mu<1): return -1
    beta=(s0-z)/(2*b-s0)
    gi=Gint(K,b,z,mu,beta,kind)
    if gi is None: return -1
    return (K-.5-z-beta*Ufun(b)-H_pp(K,z)-gi[0])/mu
claims3={'count':{.001:.0321,.005:.0266,.01:.0192,.015:.0113,.02:.0028,.021:.0010,.0215:.00015},
         'mass':{.001:.0521,.005:.0432,.01:.0313,.015:.0184,.02:.0046,.021:.0017,.0215:.00025}}
claims4={'count':{.001:.0754,.005:.0705,.01:.0638,.015:.0566,.02:.0488,.025:.0404,.03:.0315,.035:.0219,.04:.0100},
         'mass':{.001:.1224,.005:.1145,.01:.1039,.015:.0922,.02:.0796,.025:.0661,.03:.0516,.035:.0360,.04:.0165}}
def opt_shared(K,kap,kind,Ufun,amax,start):
    def f(p):
        b,z,mu=p
        if b>=amax: return 1
        return -shared_bound(K,kap,b,z,mu,kind,Ufun)
    best=None
    for st in start:
        res=minimize(f, st, method='Nelder-Mead', options={'xatol':1e-9,'fatol':1e-13,'maxiter':6000})
        if best is None or res.fun<best.fun: best=res
    return -best.fun, best.x
print("\n[37de46f] shared cofactor, BT angular cap")
for kind in ('count','mass'):
    mu0=.675 if kind=='count' else .418
    for kap,cl in claims3[kind].items():
        out=[]
        for K in (K0,1.67):
            v,x=opt_shared(K,kap,kind,U_bt,1.0,[[.63+kap,.94+kap/5,mu0]])
            out.append(v)
        print(f"  {kind} kappa={kap}: K=5/3 {out[0]:.6f}, K=1.67 {out[1]:.6f}; certified {cl}")
v,x=opt_shared(K0+5e-5,.023,'count',U_bt,1.0,[[.653,.95,.6786]]); print(f"  count kappa=.023 @K=5/3+5e-5: {v:.6f} (cert .0007)")
v,x=opt_shared(K0+5e-5,.023,'mass',U_bt,1.0,[[.653,.95,.4167]]); print(f"  mass  kappa=.023 @K=5/3+5e-5: {v:.6f} (cert .0012)")

print("\n[6ef345d] shared cofactor, Iwaniec angular cap (a<=.6666)")
for kind in ('count','mass'):
    mu0=.676 if kind=='count' else .418
    for kap,cl in claims4[kind].items():
        out=[]
        for K in (K0,1.67):
            v,x=opt_shared(K,kap,kind,U_iw,.6666,[[min(.6265+1.15*kap,.6665),.937+kap/2,mu0]])
            out.append(v)
        print(f"  {kind} kappa={kap}: K=5/3 {out[0]:.6f}, K=1.67 {out[1]:.6f}; certified {cl}")

# supremum of supported kappa (count), worst K in band ~ check both ends
def sup_kappa(Ufun,amax,K):
    lo,hi=.01,.08
    for _ in range(30):
        mid=(lo+hi)/2
        v,_=opt_shared(K,mid,'count',Ufun,amax,[[min(.6265+1.15*mid,amax-1e-4),.937+mid/2,.68],[amax-2e-4,.96,.685]])
        if v>0: lo=mid
        else: hi=mid
    return lo
for K in (K0,1.67):
    kb=sup_kappa(U_bt,1.0,K); ki=sup_kappa(U_iw,.6666,K)
    print(f"  sup supported kappa (count) at K={K:.5f}: BT {kb:.5f}, Iwaniec(a<=.6666) {ki:.5f}, ratio {ki/kb:.3f}")

print("\n[6ef345d] Iwaniec triple cap")
print("  U_I(.59413)", U_iw(.59413), " c cap at K=1.67:", ccap(.59413,1.67,U_iw(.59413)))
r=minimize_scalar(lambda b: ccap(b,1.67,U_iw(b)), bounds=(.56,.6666), method='bounded')
print(f"  best Iwaniec triple cap over a at K=1.67: c<{r.fun:.6f} (a={r.x:.5f})")
r=minimize_scalar(lambda b: ccap(b,1.67,U_bt(b)), bounds=(.56,.75), method='bounded')
print(f"  best BT triple cap over b at K=1.67: c<{r.fun:.6f} (b={r.x:.5f})")
QD=.306-.213-2*math.log(.5/.4996)-.001853/min(.125-.072,.975-.9241)
print("  narrow branch Q_D lower:", QD)

# inherited 85f8ebc budget Delta(5/3,.31) used by the 6ef345d narrow branch (quadrature, not closed form)
z,u,bb,h=.9241,.072,.31,.5
M=quad(lambda w:(u-w)*2/(h-w),0,u)[0]
D=z*(1-bb)+(K0-u)*bb+M+H_pp(K0,z)-(K0-h)
print("  85f8ebc Delta(5/3,.31) =",D," (note: <.001853); M =",M)
