# Independent check of ChatGPT comment 7987487868 on PR #88: exponent pair (2/7,4/7) after two CRT shifts,
# t in [.900,.935], K in [5/3,1.68]. Conditional on #81.
from fractions import Fraction as F
import itertools, mpmath as mp
# exponent pair algebra
A=lambda p:(p[0]/(2*p[0]+2),(p[0]+p[1]+1)/(2*p[0]+2)); B=lambda p:(p[1]-F(1,2),p[0]+F(1,2))
assert B(A(A(B((F(0),F(1))))))==(F(2,7),F(4,7)); print("BA^2B(0,1) = (2/7,4/7)")
# normalized bound with L=|g'|~F/U, sum <= L^k N^l + 1/L, divide by U
k,l=F(2,7),F(4,7)
# exponents of F and U: (F/U)^k U^l / U = F^k U^(l-k-1)
assert l-k-1==F(-5,7); print("normalized: F^(2/7) U^(-5/7) + 1/F")
# fourth-root conditions: F0^(2/7) U^(-5/7) <= P^(-4e0)  <=>  F0^2 <= U^5 P^(-28 e0); 1/F0 <= P^(-4e0)
D=lambda K,t:(9*t-13*K/3-F(2,1000))/226
Bp=lambda K,t:(4*t-2*K-F(5,10000))/78
C=lambda K,t:F(1,1000)+F(28,1000)*(t-F(82,100))
E=lambda K,t:(5*t-7*K/3-F(11,10000))/172
mins=None
for K,t,eta in itertools.product([F(5,3),F(168,100)],[F(9,10),F(935,1000)],[F(0),F(1,100000)]):
    xi=eta/10; d=D(K,t); lam=1-K/6-t/2+d; s=1-t-eta; r=lam-s
    u=t-K/3+2*d+eta+xi; j=2*K/3-t+2*d+eta+xi; G=6*d+F(3,100000)
    assert u==lam+r+t-1+xi
    m=[u-lam-2*G,u-r-4*G,j-G,7*u-2*(K-t)-40*G,K-t-u+G,K-2*r-s-t-F(1,5),d-Bp(K,t),d-C(K,t),d-E(K,t)]
    assert r>0 and lam<t and G<F(32,1000)
    # derivation from the exponent-pair window, for all a in [0,G)
    for a in [G*i/40 for i in range(40)]:
        e0=G-a; Fe=K-t-(u-a)+6*e0
        assert Fe-4*e0>0 and 5*(u-a)-28*e0-2*Fe>0
    mins=m if mins is None else [min(x,y) for x,y in zip(mins,m)]
print("min margins:",[round(float(x),7) for x in mins])
claimed=[.02953,.06841,.15500,.0008,.37331,.07667,.0000616,.0003794,.0002537]
for x,c in zip(mins,claimed): assert x>=F(c).limit_denominator(10**7)-F(1,10**9),(float(x),c)
K=F(5,3)
lam=lambda d,t:1-5/18-t/2+d
mx=lambda t:max(float(Bp(K,F(t))),float(C(K,F(t))),float(E(K,F(t))))
g=mp.quad(lambda t:2/lam(mx(float(t)),float(t))-2/lam(float(D(K,F(float(t)))),float(t)),[0.9,0.935])
print("integrated cost reduction at K=5/3 vs max(B,C3,cubic):",float(g)); assert g>0.000238
# model-phase: Delta_p1 Delta_p2 sqrt, s-th derivative vs p1 p2 (d/dx)^(s+2) sqrt
mp.mp.dps=40; U=mp.mpf(10)**9
for s1,s2 in [(U/1e4,U/1e3),(U/100,U/30)]:
    for s in (1,2,3,4):
        for x0 in (U,2*U):
            g_s=mp.diff(lambda z: mp.sqrt(z+s1+s2)-mp.sqrt(z+s1)-mp.sqrt(z+s2)+mp.sqrt(z),x0,s)
            ratio=g_s/(s1*s2*mp.diff(mp.sqrt,x0,s+2)); assert abs(ratio-1)<0.15,(s,ratio)
print("model phase: g^(s) = p1 p2 (d/dx)^(s+2) sqrt x (1+O(shift/U)) for s<=4: OK")
# inverse moment: mean over 1<=h<H of H/h is ~log H
H=10**5; print("mean H/h over h<H:",sum(H/h for h in range(1,H))/H, "log H =",float(mp.log(H)))
print("ALL PASS")
