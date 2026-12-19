"""Directed comparisons for the rough composite lower bound.

Requires NumPy and the two earlier scripts named in the imports.
Only the printed diagnostics use floating point.
"""
from fractions import Fraction as Q
import numpy as np
from pair_budget_20261219 import integral, log_approx
from signed_pair_deficits_20261219 import cu, eu, el, cl, H, S

if not __debug__:
    raise RuntimeError("Enable assertions")

a, low, top = Q("1.3355"), Q(5,3), Q("1.68")
A, B, C, D = map(Q,("1.02665","1.681",".38945","1.12"))
assert B>C and D>0
assert A - top*C - (B-C)**2/(4*D)>0
assert A - Q(".68")*C - (B-C)**2/(4*D)>Q(1,3)
assert A - 1 - (B-a)**2/(4*D)>0
assert A - Q(".9966") - (B-Q("1.32"))**2/(4*D)>0
assert 3*(Q(".253")+Q(".44")*Q(".18"))==Q(".9966")<1
payment = A-(B+C)/4+3*D/32
assert payment == Q(".6140375")
# Lower sieve for upper triangle and tail mass at x=28.
idx=Q(".16")*28*H
assert idx.denominator==1
assert Q(int(el[int(idx)]),S)/Q(".16")>Q("15.6155")
# Directed upper total minus direct lower on the first six multiplicities.
Rplus = Q(int(cu[28*H])+int(eu[28*H]),2*S)
grid=np.arange(H,27*H,dtype=np.int64)
r=np.zeros(28*H+1,dtype=np.int64)
r[H:]=S
Rlo=Q(1)
err=-(-S//(2*H**3))
for j in range(2,7):
    v=grid[(j-2)*H:]
    inc=np.maximum(0,r[(j-1)*H:27*H]//(2*v)+r[(j-1)*H+1:27*H+1]//(2*(v+1))-err)
    assert int(inc.max())*28*H<2**63 and inc.min()>=0
    r=np.zeros_like(r)
    r[j*H+1:]=np.cumsum(inc)
    Rlo+=Q(int(r[-1]),S)
assert Rplus-Rlo<Q(".24822")
Rminus=Q(int(cl[28*H])+int(el[28*H]),2*S)
assert Rminus-1>Q("14.720")
print("Tail upper, average row payment",float(Rplus-Rlo),float(payment))

# J_c is no smaller than its left endpoint on this short band.
mid=Q("1.5")
def g(s):
    return log_approx(2*s-1 if s<=mid else 1/(s-1))/s
deficit=2/(3*a)
vprime = g(low)-a*integral([(low-deficit,mid,g),(mid,low,g)],10)[1]
assert vprime>0
curvature = 1/(low*(low-1))+(a+1/low)*Q(".47")
assert curvature<Q("1.9")
assert 1-a*(low-1)<Q(".11") and 1+1/a-top>Q(".068")
assert log_approx(Q(4,3))>Q(".287")
assert (a*Q(".287")-Q(".11")/(low-1))*Q(".068")>Q(".95")*(top-low)

# On the lower square at K=1.68 prove the joint upper enclosure for
# (15.6155 + r*p) J_L minus its downweighted lower-sieve integral.
n, scale = 1512,10**7
width=Q(".18")
def kernel(i,modified):
    w=Q(".68")-width*i/n
    if modified and w>=Q(".5"):
        return Q(".253")+Q(".44")*(Q(".68")-w)
    return max(Q(1,3),1-a*w)
def upper(q):return -(-q*scale//1)
def lower(q):return q*scale//1
def array(f):
    return np.array([f(i) for i in range(2*n+1)],dtype=np.int64)
c_hi=array(lambda i:upper(kernel(i,False)))
g_lo=array(lambda i:lower(kernel(i,True)))
# Table indexed by 28*d*H. Exact level grid chosen for all affine pieces.
def exact(q):
    t = 28*H*q
    assert t.denominator==1
    return int(t)
idx0=int(28*H*Q(".076"))  # round this constant down only
idx1=exact(Q(".0975"))
idx2=exact(Q(".5"))
idx3=exact(Q(".16"))
step=exact(width/n)
assert step%8==0 and 3*top-5==Q(".04")<Q(".05")<Q(".076")
cap=Q("15.6155")
loE=np.zeros(idx3+1,dtype=np.int64)
for i in range(idx0,idx3+1):
    loE[i]=lower(min(cap,Q(int(el[i])*28*H,S*i)))
assert 0<loE[idx0:].min()<=loE.max()<16*scale
assert 23*4*scale**2<2**63 and n*n*100*scale<2**63 and (100*n)**2*scale<2**63
def price(goal,surcharge,ref=Q("14.472"),mass=Q("1.24822")):
    w_hi=upper(cap+surcharge*goal)
    assert w_hi<23*scale
    j=np.arange(n,dtype=np.int64)
    den=50*n+18*j
    ans=0
    for i in range(n):
        # Lower multiplier at top right corner, symmetric lengths.
        uv=np.minimum(i,j)+1
        vv=np.maximum(i,j)+1
        indices=np.maximum(np.maximum(idx0, idx1-step//8*uv),
                           np.minimum(idx3,idx2-step*(2*uv+vv)))
        assert idx0<=indices.min()<=indices.max()<=idx3
        inv=-(-(100*n)**2*scale//(den[i]*den))
        cost=-((-w_hi*c_hi[i+j+2])//scale)-loE[indices]*g_lo[i+j]//scale
        assert 0<=cost.min()<=cost.max()<23*scale and inv.max()<=4*scale
        ans+=int(np.sum(-((-cost*inv)//scale)))
    joint=Q(ans,2*n*n*scale)*width**2
    jfactor=cap-ref*goal
    assert jfactor>0
    reserve=jfactor*Q(".1281033")-joint-payment*mass
    print("surcharge, ratio, combined cost upper, remaining gap",*[float(x) for x in (surcharge,goal,joint,reserve)])
    return reserve
gap=price(Q(".580"),Q("12.496"))
uniform=price(Q(".648"),Q(0))
full=price(Q(".718"),Q(0),Q("14.720"),Q(1))
assert gap>Q(".0006") and uniform>Q(".0003") and full>Q(".0002")
