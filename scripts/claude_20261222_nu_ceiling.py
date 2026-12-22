"""Independent verification of the nu-family ceiling (issue #1 comment 7932776932).

Audited claim: granting the unsupported joint s-average (17) formal square-root
cancellation (nu = 1/2) and keeping the diagonal and shift constraints, the profile
becomes lambda_{FA,nu} = (14 - K - 10t + 2nu(1-t))/14; the combined FA_nu + F cost is
decreasing in nu on [0,1/2], so nu = 1/2 is this family's best case, and at K = 5/3 it
gives the exact cost (28/11)log(282/161) + 4 log(23/16) = 2.878356135366766, still
2.46716 x (7/6).

Everything below is recomputed from the displayed formulas. The crossing is solved
symbolically rather than taken from the comment, each integral is computed numerically
and in closed form, the monotonicity in nu is checked on a grid rather than argued, and
the constraint thresholds are re-derived at nu = 0 and nu = 1/2.

The last block is this lane's own addition: the formal nu that would be needed to reach
the closing budget.

Run: python3 -I scripts/claude_20261222_nu_ceiling.py
"""
import mpmath as mp, sympy as sp
from fractions import Fraction as Fr
mp.mp.dps=30
K=Fr(5,3)
print("== the nu-family: lambda_{FA,nu} = (14-K-10t+2nu(1-t))/14 ==")
t,nu,Ks=sp.symbols('t nu K',positive=True)
lam_nu=(14-Ks-10*t+2*nu*(1-t))/14
lam_F =(6-Ks-3*t)/6
cr=sp.solve(sp.Eq(lam_nu,lam_F),t)[0]
print("   crossing t_c(nu,K) =", sp.simplify(cr))
print("   at nu=1/2, K=5/3 :", sp.nsimplify(cr.subs({nu:sp.Rational(1,2),Ks:sp.Rational(5,3)})),
      "=", float(cr.subs({nu:sp.Rational(1,2),Ks:sp.Rational(5,3)})))
print("   at nu=0  , K=5/3 :", sp.nsimplify(cr.subs({nu:0,Ks:sp.Rational(5,3)})), "(= 20/27, the FA crossing)")

print("\n== exact cost at nu=1/2, K=5/3 ==")
tc=Fr(29,36)
I1=mp.quad(lambda x: 28/(15-float(K)-11*x), [0.5,float(tc)])
I2=mp.quad(lambda x: 12/(6-float(K)-3*x), [float(tc),1.0])
c1=mp.mpf(28)/11*mp.log(mp.mpf(282)/161); c2=4*mp.log(mp.mpf(23)/16)
print(f"   numeric  int_{{1/2}}^{{29/36}} C = {mp.nstr(I1,13)}   closed (28/11)log(282/161) = {mp.nstr(c1,13)}")
print(f"   numeric  int_{{29/36}}^{{1}}  C_F = {mp.nstr(I2,13)}   closed 4 log(23/16)        = {mp.nstr(c2,13)}")
tot=c1+c2
print(f"   total = {mp.nstr(tot,19)}   claimed 2.878356135366766")
fa=mp.mpf(14)/5*mp.log(mp.mpf(198)/133)+4*mp.log(mp.mpf(19)/12)
print(f"   improvement over FA+F {mp.nstr(fa,13)} : {mp.nstr(fa-tot,10)}  claimed 0.0739433090"
      f"   ({mp.nstr(100*(fa-tot)/fa,4)}%, claimed 2.50%)")
print(f"   ratio to 7/6 = {mp.nstr(tot/(mp.mpf(7)/6),7)}  claimed 2.46716")
print(f"   excess over budget = {mp.nstr(tot-mp.mpf(7)/6,11)}  claimed 1.7116894687")

print("\n== is the cost monotone decreasing in nu on [0,1/2]?  (their envelope claim) ==")
def cost(nv):
    Kf=float(K); tcn=float((3+4*Kf+2*nv)/(12+2*nv)) if False else None
    tcn=float(sp.nsimplify(cr.subs({nu:sp.Rational(nv).limit_denominator(10**6),Ks:sp.Rational(5,3)})))
    a=mp.quad(lambda x: 28/(14-Kf-10*x+2*nv*(1-x)), [0.5,tcn])
    b=mp.quad(lambda x: 12/(6-Kf-3*x), [tcn,1.0])
    return tcn,a+b
prev=None
for nv in [0,0.1,0.2,0.3,0.4,0.5]:
    tcn,c=cost(nv)
    flag="" if prev is None else ("  DECREASING" if c<prev else "  *** NOT decreasing ***")
    print(f"   nu={nv:4.2f}: t_c={tcn:.6f}  cost={mp.nstr(c,12)}{flag}")
    prev=c

print("\n== do the constraints still hold at nu=1/2?  (they claim 'unchanged') ==")
h=(4*t-Ks+2*nu*(1-t))/14
shift=sp.simplify(6*h-t)          # alpha+2rho-t at delta=0
third=sp.simplify(1+t-Ks-2*h)     # third-term K-correction numerator
for nv,lbl in [(0,'nu=0 (FA)'),(sp.Rational(1,2),'nu=1/2')]:
    s=sp.simplify(shift.subs({nu:nv,Ks:sp.Rational(5,3)}))
    th=sp.simplify(third.subs({nu:nv,Ks:sp.Rational(5,3)}))
    print(f"   {lbl:10s}: shift 6h-t = {sp.nsimplify(s)}  -> <=0 iff t <= {sp.nsimplify(sp.solve(sp.Eq(s,0),t)[0])}")
    print(f"               third 1+t-K-2h = {sp.nsimplify(th)}  -> <=0 iff t <= {sp.nsimplify(sp.solve(sp.Eq(th,0),t)[0])}")

print("\n== this lane's addition: how much cancellation would actually be needed? ==")
Kf=5/3.
def cost_nu(nv):
    tcn=float(2*(2*Kf+3*nv)/(3*(2*nv+3))); tcn=min(max(tcn,0.5),1.0)
    a=mp.quad(lambda x: 28/(14-Kf-10*x+2*nv*(1-x)), [0.5,tcn]) if tcn>0.5 else mp.mpf(0)
    b=mp.quad(lambda x: 12/(6-Kf-3*x), [tcn,1.0]) if tcn<1 else mp.mpf(0)
    return a+b
print("   formal extrapolation of the family beyond its meaningful range (nu>1/2 would be")
print("   better-than-square-root cancellation in s, which does not exist):")
for nv in [0.5,1,2,3,5]:
    print(f"      nu={nv:4.1f}: t_c={2*(2*Kf+3*nv)/(3*(2*nv+3)):.6f}  cost={mp.nstr(cost_nu(nv),10)}")
lo,hi=0.5,200.0                      # bisection: cost_nu is monotone decreasing in nu
assert cost_nu(lo)>mp.mpf(7)/6>cost_nu(hi), "DEGENERATE TEST: budget not bracketed"
for _ in range(80):
    mid=(lo+hi)/2
    if cost_nu(mid)>mp.mpf(7)/6: lo=mid
    else: hi=mid
root=mp.mpf((lo+hi)/2)
print(f"   formal nu with cost = 7/6 : nu = {mp.nstr(root,8)}  = {mp.nstr(root/mp.mpf('0.5'),4)}x the")
print("   square-root ceiling nu=1/2.  The family misses the budget by a factor ~53 in the")
print("   cancellation exponent, not by a small margin.")
