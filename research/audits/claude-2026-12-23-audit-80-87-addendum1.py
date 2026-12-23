# Independent check of the ChatGPT cross-audit on PR #88 (comment 7985789678):
# two CRT shifts + third-derivative test on t in [7/8, 9/10], K in [5/3, 1.68].
from fractions import Fraction as F
import itertools, math
import mpmath as mp

eta0=F(1,100000)
def params(K,t,eta):
    xi=eta/10
    D=(5*t-F(7,3)*K-F(11,10000))/172
    lam=1-K/6-t/2+D
    sig=1-t-eta; rho=lam-sig
    u0=t-K/3+2*D+eta+xi; j0=F(2,3)*K-t+2*D+eta+xi
    G=6*D+F(3,100000)
    assert u0==lam+rho+t-1+xi and j0==K+u0-2*t
    m=[u0-lam-2*G, u0-rho-4*G, j0-G, 4*u0-(K-t)-30*G, K-t-u0-18*G]
    aux=K-2*rho-sig-t-F(1,5)
    return D,lam,rho,m,aux
Ks=[F(5,3),F(168,100)]; ts=[F(7,8),F(9,10)]; etas=[F(0),eta0]
mins=[None]*5; amin=None
for K,t,e in itertools.product(Ks,ts,etas):
    D,lam,rho,m,aux=params(K,t,e)
    assert rho>0 and lam<t
    mins=[x if mm is None else min(mm,x) for mm,x in zip(mins,m)]
    amin=aux if amin is None else min(amin,aux)
print("min margins (8'):",[float(x) for x in mins]); print("aux margin:",float(amin))
claimed=[.0034115,.0905309,.1968948,.0002,.0315478]
for x,c in zip(mins,claimed): assert x>=F(c).limit_denominator(10**9)-F(1,10**8), (x,c)
assert min(mins)>0 and amin>F(115119,10**6)-F(1,10**6)
# Derivation of (8') from the cubic test: F0 exponent = K-t-(u0-a)+6e0, e0=G-a
# lower: F0 >= P^(24 e0); upper: F0 <= U^3 P^(-24 e0); check reduction for a in [0,G]
for K,t,e in itertools.product(Ks,ts,etas):
    D,lam,rho,m,aux=params(K,t,e)
    u0=t-K/3+2*D+e+e/10; G=6*D+F(3,100000)
    for a in [G*i/20 for i in range(21)]:
        e0=G-a; Fexp=K-t-(u0-a)+6*e0
        assert Fexp-24*e0>0 and 3*(u0-a)-24*e0-Fexp>0
print("cubic-test window P^(24e0) << F0 << U^3 P^(-24e0) holds for all a in [0,G]")
# Comparisons with previous increments
B=lambda K,t:(4*t-2*K-F(5,10000))/78
C3=lambda t:F(1,1000)+F(28,1000)*(t-F(82,100))
A=lambda K,t:(F(3,2)*t-1-K/6-F(1,10000))/11
dB=min(params(K,t,F(0))[0]-B(K,t) for K in Ks for t in ts)
dC=min(params(K,t,F(0))[0]-C3(t) for K in Ks for t in ts)
dA=min(params(K,t,F(0))[0]-A(K,t) for K in Ks for t in ts)
print("Delta3-B min",float(dB),"Delta3-C3 min",float(dC),"Delta3-A min",float(dA))
assert dB>F(13418,10**8) and dC>F(9895,10**8)
# Cost reduction at K=5/3 vs max(B,C3) (and vs max(min(A,B),C3)) by fine quadrature
K=F(5,3)
def lam(d,t): return 1-float(K)/6-t/2+d
d3=lambda t:float(params(K,F(t),F(0))[0])
old=lambda t:max(min(float(A(K,F(t))),float(B(K,F(t)))),float(C3(F(t))))
mp.mp.dps=30
g=mp.quad(lambda t:2/lam(old(float(t)),float(t))-2/lam(d3(float(t)),float(t)),[0.875,0.9])
print("integrated cost reduction at K=5/3:",float(g))
# their exact lower-sum certificate
a=F(7,8); b=F(9,10)
d=lambda t:(5*t-7*K/3-F(11,10000))/172
lamf=lambda t:1-K/6-t/2+d(t)
gain=F(0)
for i in range(100):
    x=a+(b-a)*i/100; y=x+(b-a)/100
    gain+=2*(y-x)*min(d(z)-gg(z) for z in (x,y) for gg in (lambda s:B(K,s),C3))/lamf(x)**2
print("certificate lower sum:",float(gain)); assert gain>F(16,100000)
# validity of the lower sum: 2/l1-2/l2 = 2(l2-l1)/(l1 l2) >= 2(d3-dold)/l2^2 with l2>=l1, l2 decreasing in t
assert all(lamf(a+(b-a)*F(i,100))>=lamf(a+(b-a)*F(i+1,100)) for i in range(100))
# Third-derivative scaling for the double difference of c*sqrt(x): sign and size vs d1h1d2h2*|f^(5)|
mp.mp.dps=40
U=mp.mpf(10)**8
f=lambda x: mp.sqrt(x)
for (s1,s2) in [(U/1e3,U/1e2),(U/1e4,U/1e3),(U/50,U/20)]:
    for x0 in [U,1.5*U,2*U]:
        dd3=lambda x: mp.diff(lambda z: f(z+s1+s2)-f(z+s1)-f(z+s2)+f(z),x,3)
        ratio=dd3(x0)/(s1*s2*mp.diff(f,x0,5))
        assert 0.8<ratio<1.05, ratio
print("double difference f''' = d1d2 f^(5) (1+O(shift/U)), constant sign: OK")
print("ALL PASS")
