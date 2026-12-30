"""Rational certificates of the joint cutoff interpolation and J=2
contiguous-cutoff Loewner monotonicity, and failure for J=3."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import runpy
import sympy as sp
grid=runpy.run_path(str(Path(__file__).with_name('chatgpt-2026-12-30-wall-II-denominator-grid.py')))
logb=grid['logb'];denom=grid['denom'];merge=grid['merge']
def H(J):
 return sp.Matrix(J+1,J+1,lambda i,j: 1 if i==j==0 else sp.Rational(1,max(i,j)) if min(i,j)==0 else sp.Rational(1,i*j)+sp.Rational(1,i+j))
for J in range(1,9):
 G=H(J);D=sp.diag(*range(J+1))
 # H + DH+HD has the same covariance and shifted means (1+1/i).
 u=sp.Matrix([sp.Rational(1,i)+1 for i in range(1,J+1)])
 C=sp.Matrix(J,J,lambda i,j:sp.Rational(1,i+j+2))
 assert G+D*G+G*D==sp.Matrix.vstack(sp.Matrix.hstack(sp.ones(1,1),u.T),sp.Matrix.hstack(u,C+u*u.T))
 # Hilbert integral gives positivity all J; these fixed sizes check identity.
 assert all(C[:i,:i].det()>0 for i in range(1,J+1))
G=H(2);D=sp.diag(0,1,2)
T=sp.Rational(7,8)*G+D*G+G*D
ms=[T[:i,:i].det() for i in range(1,4)]
assert ms==[sp.Rational(7,8),sp.Rational(33,128),sp.Rational(7,36864)]
l,u=logb(F(2));assert u<F(5,7)
alpha_lo=F(3,2)/(1+u);alpha_hi=F(3,2)/(1+l)
assert alpha_lo>F(7,8)
print('J2 derivative floor',ms,'uniform contiguous alpha lower',float(alpha_lo))
G=H(3);D=sp.diag(0,1,2,3);v=sp.Matrix([1,sp.Rational(-4,5),4,-4])
Q=F((v.T*G*v)[0]);R=F((v.T*(D*G+G*D)*v)[0])
assert (Q,R)==(F(181,225),F(-56,75))
assert Q*alpha_hi+R<0
print('J3 derivative counterexample at L/a=2:',float(Q*alpha_hi+R),'negative with exact rational enclosure')
# Concrete old test with a fixed regular prefix and variable delta.
eta=F('.04');C0=F('.09946');A=F('.02')
# For delta in [.4,.5] cutoff a=delta eta and L=C0-a, contiguous and r>1.
for delta in [F(2,5),F(9,20),F(1,2)]:
 a=delta*eta;L=C0-a
 assert a<=A<=eta and L>=eta and L>=a
 lo,hi,_=denom(L,[(a,L)],512)
 print('delta',delta,'L/a',float(L/a),'scalar cap enclosure',float(1/hi),float(1/lo))
# Any finite-support jump interval, e.g. a noncontiguous test delta0=.4,
# delta1=.41. Interpolation with rational tangent lower factor.
b0,b1=F('.4'),F('.41')
factor=max(b0/b1,1-F(7,8)*(b1/b0-1))
assert factor==F(313,320) and factor>b0/b1
print('general interval lower factor',factor,float(factor))
