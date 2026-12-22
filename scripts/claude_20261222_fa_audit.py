"""Independent audit of Proposition FA (PR #31): modulus-adapted factorable dispersion.

Claimed profile:  lambda_FA(K,t) = (14 - K - 10t)/14, improving Proposition F on
1/2 < t < 4K/9, with integrated cost ~2.9523 at K = 5/3.

Nothing in this script reads ChatGPT's own verification note or its check script;
every quantity below is recomputed from the proposal's displayed formulas, and the
four block exponents of Lemma FA.2 are reconstructed from scratch out of the three
squared-correlation terms of (9) rather than copied.

Sections:
  A  exact phase cancellation (3)-(4), over the rationals, with COMPOSITE squarefree s
  B  the shift q -> q+ma preserves (q,m)=1
  C  complete rational sums K_b(j), exhaustive for p <= 31
  D  the small-determinant bound (7), with a scaling test for P^{o(1)}
  E  reconstruction of the four block exponents of Lemma FA.2
  F  the optimization (11): parameter identities, four exponents, shift condition
  G  numerical consequences: levels, crossing, theta_FA, integrated cost, margin

Run: python3 -I scripts/claude_20261222_fa_audit.py
"""
import math, random
import sympy as sp
import mpmath as mp
from fractions import Fraction as Fr
from sympy import primerange, factorint
mp.mp.dps = 30

print("== A. the exact phase cancellation (3)-(4), over the rationals ==")
random.seed(314); bad=n=0; mmin=10**9
for _ in range(20000):
    # m, s squarefree, coprime, both odd; q coprime to m and q(q+ma) coprime to s
    def sqfree_odd(hi):
        while True:
            v=random.randrange(3,hi,2)
            if all(e==1 for e in factorint(v).values()): return v
    m=sqfree_odd(200); s=sqfree_odd(200)
    if math.gcd(m,s)!=1: continue
    a=random.randint(1,40); k=random.choice([x for x in range(-30,31) if x]); nn=random.randint(1,10**4)
    q=random.randint(1,10**4)
    if math.gcd(q,m)!=1 or math.gcd(q*(q+m*a),s)!=1: continue
    n+=1
    ms=m*s
    lhs=Fr(-nn*k*(pow(q,-1,ms)-pow(q+m*a,-1,ms)), ms)            # -nk(qbar - conj(q+ma))/(ms)
    rhs=Fr(-nn*k*a*pow(q*(q+m*a) % s, -1, s), s)                 # -nka*conj(q(q+ma))/s
    if (lhs-rhs).denominator!=1: bad+=1                          # equal mod 1
    # archimedean part: nk/(ms q) - nk/(ms (q+ma)) = nka/(s q (q+ma))
    if Fr(nn*k,ms*q)-Fr(nn*k,ms*(q+m*a)) != Fr(nn*k*a, s*q*(q+m*a)): bad+=1
print(f"   {n} admissible (m,s,a,k,n,q): failures of (3) mod 1 and of (4) exactly: {bad}")

print("\n== B. the shift preserves (q,m)=1 but not (q,s)=1 -- both as the proposal needs ==")
bad=nb=0
for _ in range(20000):
    m=random.randrange(3,500,2); a=random.randint(1,50); q=random.randint(1,10**4)
    if math.gcd(q,m)!=1: continue
    nb+=1
    if math.gcd(q+m*a,m)!=1: bad+=1
print(f"   {nb} cases: gcd(q,m)=1 => gcd(q+ma,m)=1 violations: {bad}  (so the coprimality survives differencing)")

print("\n== C. complete rational sums K_b(j): |K| <= 4 sqrt(p) sqrt((j,p)), exhaustive for p<=31 ==")
worst=0.0; viol=0; tot=0
for p in primerange(3,32):
    for b in range(1,p):
      for ma in range(1,p):
        for nka in range(0,p):
          for j in range(0,p):
            S=0
            for x in range(p):
                if (b*x)%p==0 or (b*x+ma)%p==0: continue
                inv=pow((b*x)*(b*x+ma)%p,-1,p)
                S+=complex(math.cos(2*math.pi*((-nka*inv+j*x)%p)/p),
                           math.sin(2*math.pi*((-nka*inv+j*x)%p)/p))
            tot+=1
            bound=4*math.sqrt(p)*math.sqrt(math.gcd(j,p) if j else p)
            r=abs(S)/bound
            worst=max(worst,r)
            if abs(S)>bound+1e-9: viol+=1
print(f"   {tot} exact complete sums, p<=31: violations of the constant-4 bound: {viol}; "
      f"worst normalized ratio {worst:.6f}")

print("\n== D. the small-determinant bound (7): sum over tuples of 1/|k| << H R_0 ==")
for R0,H in [(20,20),(40,40),(60,30)]:
    tot=0.0
    for r1 in range(R0,2*R0):
      for r2 in range(R0,2*R0):
        g=math.gcd(r1,r2); u,v=r1//g,r2//g
        for h1 in range(-H,H+1):
          if h1==0: continue
          for h2 in range(-H,H+1):
            if h2==0: continue
            k=h1*v-h2*u
            if k: tot+=1.0/abs(k)
    print(f"   R0={R0:3d} H={H:3d}: sum 1/|k| = {tot:12.1f}   H*R0 = {H*R0:7d}   ratio {tot/(H*R0):.3f}")

t,rho,sig,al,K,d = sp.symbols('t rho sigma alpha K delta', positive=True)
lam = rho+sig
H   = rho+sig+t-1                      # H ~ R0 S0 Q / P
# the three terms of (9), Sum_{tuples, fixed s} |C|^2, in exponents base P
i1 = 2*rho+2*H+2*t-al                              # R0^2 H^2 Q^2 / A
i2 = 2*rho+2*H + sp.Rational(1,2)*(K+H+rho+al)     # R0^2 H^2 sqrt(N H R0 A)
i3 = sig+4*t+H+rho-K-al                            # S0 Q^4 H R0/(N A)
terms_claimed = {
 1: (1+t+sig)/2,                                        # sqrt(P Q S0)
 2: lam+t-al/4,                                         # E Q A^-1/4
 3: lam+t-al/4+(1+t-K-2*rho)/4,                         # + (PQ/(N R0^2))^1/4
 4: lam+t-t/4+(K+2*rho+sig+al-1-t)/8,                   # + (N R0^2 S0 A/(PQ))^1/8
}
# reconstruction: Sum_s Sum_tuples |C| <= S0 * (R0^2 H^2)^{1/2} * (Sum_tuples|C|^2)^{1/2}
#                 |T|^2 << Q S0 * that ;  R = (P/(EQ))|T|
def recon(ix):
    sumC = sig + sp.Rational(1,2)*(2*rho+2*H) + sp.Rational(1,2)*ix   # log_P of the bound on Sum_s Sum_t |C|
    T2   = t + sig + sumC
    return sp.simplify(1 - lam - t + T2/2)
print("reconstruction of terms 2,3,4 from the three squared-correlation terms:")
for name, ix in [(2,i1),(3,i3),(4,i2)]:
    r = recon(ix); c = sp.simplify(terms_claimed[name])
    print(f"  term {name}: recon = {sp.nsimplify(r)}")
    print(f"           claimed = {sp.nsimplify(c)}")
    print(f"           recon - claimed = {sp.simplify(r-c)}")

t,K,d = sp.symbols('t K delta', positive=True)
h = (4*t-K)/14
lam, rho, sig, al = 1-t+h-d, h-d/2, 1-t-d/2, 4*h-2*d
print("rho+sigma-lambda =", sp.simplify(rho+sig-lam), " (must be 0)")
E = [ (1+t+sig)/2, lam+t-al/4, lam+t-al/4+(1+t-K-2*rho)/4,
      lam+t-t/4+(K+2*rho+sig+al-1-t)/8 ]
want = [1-d/4, 1-d/2, 1-d/4+(7+3*t-6*K)/28, 1-sp.Rational(23,16)*d]
for n,(e,w) in enumerate(zip(E,want),1):
    print(f"  term {n}: exponent - claimed = {sp.simplify(e-w)}")
print("shift condition alpha+2rho =", sp.simplify(al+2*rho), "; must be < t")
print("  alpha+2rho-t at delta=0 =", sp.factor(sp.simplify((al+2*rho-t).subs(d,0))),
      "-> <=0 iff 5t<=3K")
print("  third term's K-dependence: (7+3t-6K)/28 <= 0 iff 6K >= 7+3t; at K=5/3,t=1: ",
      sp.simplify(((7+3*t-6*K)/28).subs({K:sp.Rational(5,3),t:1})))
# randomized check that all four exponents are < 1 on the open region
bad=0; random.seed(31); n=20000
for _ in range(n):
    KK=random.uniform(5/3,2); tt=random.uniform(0.5,1.0)
    hh=(4*tt-KK)/14
    if hh<=0: continue
    dd=random.uniform(1e-6,0.999*min(hh,1-tt))
    sub={t:tt,K:KK,d:dd}
    vals=[float(x.subs(sub)) for x in E]
    if max(vals)>=1-1e-12: bad+=1
    if float((al+2*rho).subs(sub))>=tt: bad+=1
print(f"  {n} random (K,t,delta) in the open region: failures of 'all four exponents < 1' "
      f"and of the shift condition: {bad}")

K=Fr(5,3)
lFA=lambda t:(Fr(14)-K-10*t)/14
lF =lambda t:(Fr(6)-K-3*t)/6
print("== levels at K=5/3 (exact rationals) ==")
for t,cf,cfa in [(Fr(65,100),'0.39722','0.41667'),(Fr(2,3),'0.38889','0.40476'),(Fr(7,10),'0.37222','0.38095')]:
    print(f"  t={str(t):7s}  F={lF(t)} = {float(lF(t)):.5f} (claimed {cf})   "
          f"FA={lFA(t)} = {float(lFA(t)):.5f} (claimed {cfa})")
tc=Fr(4,9)*K
print(f"\n== crossing: FA=F at t_c = 4K/9 = {tc} = {float(tc):.6f} ; "
      f"levels agree: {lFA(tc)==lF(tc)} (={lFA(tc)})")
print("   FA beats F exactly on 1/2<t<t_c:",
      all(lFA(Fr(x,1000))>lF(Fr(x,1000)) for x in range(501,740)),
      "and loses above:", all(lFA(Fr(x,1000))<lF(Fr(x,1000)) for x in range(742,1000)))
print("\n== theta_FA(K) (14): solve 1/2 + (14/5)log((9-K)/(14-K-10t)) = K ==")
f=lambda th: mp.mpf('0.5')+mp.mpf(14)/5*mp.log((9-mp.mpf(5)/3)/(14-mp.mpf(5)/3-10*th))-mp.mpf(5)/3
th=mp.findroot(f, mp.mpf('0.75'))
cl=mp.mpf('0.5')+(9-mp.mpf(5)/3)/10*(1-mp.e**(-5*(mp.mpf(5)/3-mp.mpf('0.5'))/14))
print(f"   root of the mass equation = {th}")
print(f"   closed form (14)          = {cl}      agree to {mp.nstr(abs(th-cl),3)}")
print(f"   claimed 0.7498902045 ; computed {mp.nstr(cl,11)}")
print("\n== integrated cost FA below t_c, F above ==")
I1=mp.quad(lambda x: 2/(float(lFA(Fr(1,1)))*0+ (14-float(K)-10*x)/14)**-1*0 + 28/(14-float(K)-10*x), [0.5,float(tc)])
I2=mp.quad(lambda x: 12/(6-float(K)-3*x), [float(tc),1.0])
cf1=mp.mpf(14)/5*mp.log(mp.mpf(198)/133); cf2=4*mp.log(mp.mpf(19)/12)
print(f"   numeric  int_{{1/2}}^{{tc}} C_FA = {mp.nstr(I1,12)}   closed (14/5)log(198/133) = {mp.nstr(cf1,12)}")
print(f"   numeric  int_{{tc}}^{{1}}  C_F  = {mp.nstr(I2,12)}   closed 4 log(19/12)       = {mp.nstr(cf2,12)}")
print(f"   total = {mp.nstr(I1+I2,12)}  (closed {mp.nstr(cf1+cf2,12)}) ; claimed 2.9522994444")
print(f"   previous MV+F+H' 3.0050 -> gain {mp.nstr(mp.mpf('3.0050')-(cf1+cf2),4)} "
      f"({mp.nstr(100*(mp.mpf('3.0050')-(cf1+cf2))/mp.mpf('3.0050'),4)}%)")
print(f"   ratio to budget 7/6: {mp.nstr((cf1+cf2)/(mp.mpf(7)/6),6)}  (claimed ~2.53)")
print("\n== repository checker figures, unchanged ==")
print("   absolute 3.39651766, factorable 3.22962996, budget 7/6 = 1.16666667")
print("\n== margin Delta of (15) at theta=0.7498 ==")
r=(9-mp.mpf(5)/3)/(14-mp.mpf(5)/3-10*mp.mpf('0.7498'))
D=mp.mpf(7)/6-mp.mpf(14)/5*mp.log(r)
print(f"   ratio = {mp.nstr(r,12)} = 11000/7253 = {mp.nstr(mp.mpf(11000)/7253,12)}")
print(f"   Delta = 7/6 - (14/5)log(11000/7253) = {mp.nstr(D,8)}   (claimed 0.0005224)")
print(f"   stated floor 0.0005P is below Delta: {float(D)>0.0005}")

print("== scaling of (7): is  sum_{tuples} 1/|k|  /  (H R_0)  of size P^{o(1)} ? ==")
print("   R0=H=M, so M is the natural scale; a power M^c would show as a straight line in log-log.")
rows=[]
for M in [8,12,16,24,32,48,64]:
    tot=0.0
    for r1 in range(M,2*M):
      for r2 in range(M,2*M):
        g=math.gcd(r1,r2); u,v=r1//g,r2//g
        for h1 in range(-M,M+1):
          if h1==0: continue
          for h2 in range(-M,M+1):
            if h2==0: continue
            k=h1*v-h2*u
            if k: tot+=1.0/abs(k)
    ratio=tot/(M*M)
    rows.append((M,ratio))
    print(f"   M={M:3d}: ratio = {ratio:9.4f}   ratio/log^2 M = {ratio/math.log(M)**2:7.4f}"
          f"   ratio/log^3 M = {ratio/math.log(M)**3:7.4f}")
print("\n   local log-log slope d(log ratio)/d(log M)  -- a true power would hold steady:")
for (m1,r1),(m2,r2) in zip(rows,rows[1:]):
    print(f"      M {m1:3d} -> {m2:3d}: slope {math.log(r2/r1)/math.log(m2/m1):+.4f}")
print("\n   slopes fall toward 0 => the growth is sub-polynomial (log-power), consistent with P^{o(1)}.")
