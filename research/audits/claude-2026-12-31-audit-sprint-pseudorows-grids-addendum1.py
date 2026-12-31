"""Addendum 1 check: integer-moment no-go at h=1/4 (ChatGPT comment 8255481062 on #169).
E_k = -a - x - s*h + (1-1/(2k))*nexp + max(D-k*z,0)/(2k), h=1/4, nexp=(3/5)D, x=0."""
from fractions import Fraction as Fr
import sympy as sp
h=Fr(1,4); K=Fr(42,25)
assert 3*h/(1+h)==Fr(3,5) and 3*h/(2-3*h)==Fr(3,5)   # Montgomery (4) and Huxley (2.23) agree at h=1/4
def E(k,a,s,theta):
    D=theta+2*a; z=K-s; n=Fr(3,5)*D
    return -a-s*h+(1-Fr(1,2*k))*n+max(D-k*z,Fr(0))/(2*k)
# symbolic boundary s=2theta
a,th=sp.symbols('a theta',positive=True)
D=th+2*a; s=2*th; z=sp.Rational(42,25)-s
E3=sp.simplify(-a-s/4+sp.Rational(5,6)*sp.Rational(3,5)*D); assert E3==0
E2=sp.expand(-a-s/4+sp.Rational(3,4)*sp.Rational(3,5)*D+(D-2*z)/4)
E2t=E2.subs(th,sp.Rational(68001,100000)); print("E2 at theta=.68001:",E2t)
assert E2t==sp.Rational(2,5)*a-sp.Rational(23988,1000000)
print("ceiling a* =",sp.solve(E2t,a)[0], float(sp.solve(E2t,a)[0]))
# strict counter-corner
a0=Fr(6,100); th0=Fr(68001,100000); s0=Fr(136001,100000)
D0=th0+2*a0; z0=K-s0
assert 2*z0<D0<3*z0 and s0<=2*Fr(6802,10000) and s0>=Fr(12909,10000)
vals={k:E(k,a0,s0,th0) for k in range(1,200)}
print("E1,E2,E3 =",[float(vals[k]) for k in (1,2,3)])

assert vals[1]==Fr(160021,2*10**6) and vals[2]==Fr(95,10**7) and vals[3]==Fr(25,10**7)
assert all(vals[k]>=vals[3]>0 for k in range(3,200))
print("OK")
