"""Independent checks for audit claude-2027-01-01-audit-121-canonical-grids-bathtub.
Run: python3 this_file.py  (exit 0 = ALL PASS)."""
from fractions import Fraction as F
from math import log, factorial
from scipy import integrate
import sympy as sp
ok=True
def chk(name,cond,val=None):
    global ok; ok&=bool(cond); print(("PASS " if cond else "FAIL ")+name+("" if val is None else f"  [{val}]"))
# --- arith21 (8decefd) exponents, independent of t
for t in [F('0.82'),F('0.88'),F('0.94')]:
    u=F('1.6')-t
    lo=F(5,3)-F('0.001')-(u+F('0.0001'))-t-11*F('0.00551'); hi=F(5,3)-u-t-11*F('0.0055')
    chk(f"arith21 T-exponents t={t}", lo>F('0.0048') and hi<F('0.0063') and u+F('0.0001')<t and u>F(1,2), (float(lo),float(hi)))
chk("arith21 q reciprocal band", log(.7801/.78)>1/20000); chk("arith21 mark band", log(.00551/.0055)>1/1200)
chk("arith21 recurrence exponent t=.94,beta=.001", abs((1-0.94-0.001)-0.059)<1e-12)
# toy grid
P=10**22; N=7324219640871491179138427823682; d=3; M=5**12
qs=(100000000817,100000000819); vs=(100000011341,100000011343)
labs=[N-d*q*M*v for q in qs for v in vs]
chk("arith21 toy: labels prime, <=P, q,v prime > sqrt P", all(sp.isprime(x) and 3<=x<=P for x in labs) and all(sp.isprime(x) and x*x>P for x in qs+vs), labs)
# --- sieve21 (eab90cc): GEM bound and true continuum integral
pfail=F(1,4096)/F('0.024')+F(2**14-2,10**9)
chk("sieve21 GEM event prob > .98", 1-pfail>F('0.98'), float(1-pfail))
def inner(u,TT):
    lo=max(u,5/3-.146-u); hi=min(TT,5/3-.005-u)
    return log(hi/lo)/u if hi>lo else 0.0
for TT,cert in [(.945,.03335),(.95,.03449),(.995,.04492)]:
    v=integrate.quad(lambda u:inner(u,TT),.5,TT,limit=500,points=[5/3-.146-TT,(5/3-.146)/2,(5/3-.005)/2,5/3-.005-TT])[0]
    chk(f"sieve21 continuum integral T={TT} exceeds cell lower bound", v>cert, v)
chk("sieve21 height fraction", (F('.0326')-F('.03'))/F('.97')>F('.0025') and F('.98')*F('.03335')>F('.0326'))
chk("sieve21 exponent 1-.945-.00353", abs(1-.945-.00353-.05147)<1e-12)
# --- arith22 (b75b595): D mean integrals independent quadrature
K=5/3
for TD,ub in [(.945,.03515),(.95,.03636),(.995,.04735)]:
    v=integrate.quad(lambda s: log(TD/(s-TD))/s, K-.147, K-.0004)[0]; chk(f"arith22 D-mean T={TD}", v<ub, v)
for a,T,ub in [(.95,.98,.02057),(.955,.99,.02420),(.958,.995,.02570),(.96,.999,.02718)]:
    v=integrate.quad(lambda t:(1-log(2*(K-t)))/t,a,T)[0]; chk(f"arith22 S-mean ({a},{T})", v<ub, v)
# --- arith23 (f493033): bathtub / completing square re-derived in floats
A=(3-1.6687)/24; D=.001333; z=.92
G=lambda a,b: 36/13*(log(b/(13/3-3*b))-log(a/(13/3-3*a)))
B=.101864063090314
loss=(D+(0.01723-(0.921-z))**2/(4*A))/0.01723
chk("arith23 wide joint >.6006", B+G(.921,.996)-loss>.6006, (loss,B+G(.921,.996)-loss))
loss2=(D+max(0,2*0.03847-0.075)**2/(4*A))/0.03847
chk("arith23 old windows >.4094", B+G(.96,.999)-loss2>.4094, (loss2,B+G(.96,.999)-loss2))
for am,Tm,lam,cl in [(.38035,.932,.02015,.0898),(.375,.9213,.01622,.1239)]:
    gm=z-1.6687+2*am; Bm=9*am/8; go=min(am-.072,z*am/1.6687)
    l=(D+max(0,lam-(Tm-z))**2/(4*A)+max(0,lam-gm)**2/(4*Bm))/lam
    X=log(.5/am)-1+.31+G(Tm,1)-l
    chk(f"arith23 marked a_m={am}", lam<=go and gm>=0 and Tm+2*am>1.6687 and 1.6687-Tm-am<am and X>cl, (l,X))
# brute-force bathtub check: density<=C, mass y on [a,inf): int (x-a) dmu >= y^2/(2C)
import random
random.seed(1); bad=0
for _ in range(2000):
    C=random.uniform(.5,5); n=50; h=random.uniform(.01,.2)
    dens=[random.uniform(0,C) for _ in range(n)]
    y=sum(dens)*h; m1=sum(dens[i]*h*((i+.5)*h) for i in range(n))
    if m1 < y*y/(2*C)-1e-12: bad+=1
chk("bathtub lemma random step densities", bad==0)
print("ALL PASS" if ok else "SOME FAIL"); raise SystemExit(0 if ok else 1)
