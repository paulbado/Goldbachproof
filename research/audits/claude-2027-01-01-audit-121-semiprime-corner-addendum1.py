# Addendum 1 check: published first-moment envelope (ChatGPT comment 8278071884 on #178)
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps=40
ok=0;bad=0
def chk(name,c):
    global ok,bad
    print(("PASS " if c else "FAIL ")+name); ok+=bool(c); bad+=not c
L=mp.log
K=Fr(5,3)
t0=(K+1)/4
chk("MV/H++ switch t0=(K+1)/4=2/3 at K=5/3", t0==Fr(2,3) and (1-t0)==(5-K-2*t0)/6)
# integrals
MV=2*L(mp.mpf(2)/(3-mp.mpf(5)/3)); HPP=mp.quad(lambda t:12/(5-mp.mpf(5)/3-2*t),[2/mp.mpf(3),1])
chk("MV integral on [1/2,2/3] = 2log(3/2)", abs(MV-2*L(1.5))<1e-30)
chk("H++ integral on [2/3,1] = 6log(3/2)", abs(HPP-6*L(mp.mpf(3)/2))<1e-25)
base=8*L(mp.mpf(3)/2); chk("base 8log(3/2)=3.2437208648653", abs(base-mp.mpf('3.2437208648653'))<1e-12)
# K-independence of H++ integral
for Kv in [mp.mpf(5)/3,1.75,1.9]:
    t0v=(Kv+1)/4; v=mp.quad(lambda t:12/(5-Kv-2*t),[t0v,1]); chk(f"H++ integral K={float(Kv):.3f} = 6log(3/2)",abs(v-6*L(1.5))<1e-20)
# Iwaniec below MV and H++ on [1/2,2/3]
for t in [Fr(1,2)+Fr(k,600) for k in range(101)]:
    pass
chk("8/(6-7t)<=2/(1-t) on [1/2,2/3] (linear: t<=2/3)", all(Fr(8)/(6-7*t)<=Fr(2)/(1-t) for t in [Fr(1,2)+Fr(k,600) for k in range(101)]))
chk("8/(6-7t)<=12/(5-K-2t) on [1/2,2/3]", all(Fr(8)/(6-7*t)<=Fr(12)/(5-K-2*t) for t in [Fr(1,2)+Fr(k,600) for k in range(101)]))
IW=mp.mpf(8)/7*L(mp.mpf(15)/8)+6*L(1.5)
chk("Iwaniec envelope (8/7)log(15/8)+6log(3/2)=3.1512005451317", abs(IW-mp.mpf('3.1512005451317'))<1e-12)
E=[Fr(1,2),Fr(34,67),Fr(12,23),Fr(32,61),Fr(8,15),Fr(7,13),Fr(6,11),Fr(4,7)]
T=[(240,184,217),(8,5,5),(32,32,43),(24,16,17),(48,40,49),(16,11,12),(32,28,35)]
sav=mp.mpf(0)
for (l,h),(c,A,B) in zip(zip(E,E[1:]),T):
    pos=A-B*h>0 and A-B*l>0
    le=all(Fr(c)/(A-B*t)<=Fr(8)/(6-7*t) for t in (l,h))  # both sides: c(6-7t)-8(A-Bt) linear in t
    chk(f"band [{l},{h}] cap {c}/({A}-{B}t): denominators>0, cap<=Iwaniec", pos and le)
    s=mp.mpf(8)/7*L((6-7*mp.mpf(l.numerator)/l.denominator)/(6-7*mp.mpf(h.numerator)/h.denominator)) - mp.mpf(c)/B*L((A-B*mp.mpf(l.numerator)/l.denominator)/(A-B*mp.mpf(h.numerator)/h.denominator))
    sav+=s
chk("Xi-band saving = 0.0032302480061", abs(sav-mp.mpf('0.0032302480061'))<1e-12)
S=IW-sav
chk("limsup S <= 3.1479702971256 < 3.148", abs(S-mp.mpf('3.1479702971256'))<1e-12 and S<3.148)
chk("reduction vs 8log(3/2) = 0.09575056774", abs(base-S-mp.mpf('0.09575056774'))<1e-10)
# continuity at internal switches (adjacent formulas agree)
for p,a,b in [(Fr(12,23),T[1],T[2]),(Fr(8,15),T[3],T[4]),(Fr(6,11),T[5],T[6]),(Fr(34,67),T[0],T[1])]:
    chk(f"adjacent caps agree at {p}", Fr(a[0])/(a[1]-a[2]*p)==Fr(b[0])/(b[1]-b[2]*p))
print(f"{'ALL PASS' if bad==0 else 'FAILURES'} ({ok} of {ok+bad} items)")
